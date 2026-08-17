"""Track geometry: from a raw centreline to a clean curvature profile kappa(s).

This is the half of a lap simulator that people underestimate. The solver is
forty lines of physics; getting kappa(s) that is neither noisy nor
over-smoothed is where the real error budget lives.

The pipeline:

1. project lat/lon to a local metric frame,
2. drop duplicate points,
3. fit a **periodic smoothing spline** -- the smoothing is the whole point,
   because curvature is a second derivative and second derivatives amplify
   digitising noise brutally,
4. resample at a constant arc-length step (default 1 m),
5. differentiate analytically for kappa(s).

Why a *smoothing* spline and not an interpolating one: an interpolating spline
passes exactly through every hand-placed OSM node, including the ones a mapper
put down half a metre off the true centreline. A 0.5 m wiggle over a 10 m
baseline is a ~50 m radius of curvature -- i.e. noise alone invents a hairpin
in the middle of the main straight. The smoothing factor is how we say "trust
the nodes to about sigma metres, not exactly".
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.interpolate import splev, splprep
from scipy.signal import savgol_filter

from .geo import to_latlon, to_local_xy


@dataclass
class Track:
    """A circuit centreline resampled at constant arc-length steps.

    Attributes
    ----------
    s : arc length along the lap, metres, starting at 0 and strictly increasing
    x, y : local metric coordinates (x East, y North)
    lat, lon : the same points back in WGS84
    kappa : signed curvature, 1/m. Positive = turning left (counter-clockwise).
    segment : name of the OSM way each point came from, for labelling corners
    """

    s: np.ndarray
    x: np.ndarray
    y: np.ndarray
    kappa: np.ndarray
    lat: np.ndarray
    lon: np.ndarray
    segment: np.ndarray
    origin: tuple[float, float]
    meta: dict = field(default_factory=dict)

    @property
    def length(self) -> float:
        """Lap length in metres."""
        return float(self.s[-1] + self.ds[-1])

    @property
    def ds(self) -> np.ndarray:
        """Distance from each point to the next, wrapping at the finish line."""
        d = np.diff(self.s)
        # the closing step: the resampler produces a uniform grid, so reuse it
        return np.append(d, d[-1] if len(d) else 0.0)

    @property
    def radius(self) -> np.ndarray:
        """Radius of curvature in metres (inf on straights)."""
        with np.errstate(divide="ignore"):
            return 1.0 / np.abs(self.kappa)

    @property
    def direction(self) -> str:
        """'clockwise' or 'counter-clockwise', from the signed enclosed area."""
        area = 0.5 * np.sum(
            self.x * np.roll(self.y, -1) - np.roll(self.x, -1) * self.y
        )
        return "counter-clockwise" if area > 0 else "clockwise"

    def to_csv(self, path) -> None:
        import csv

        with open(path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["s_m", "x_m", "y_m", "lat", "lon", "kappa_1pm", "segment"])
            for i in range(len(self.s)):
                w.writerow(
                    [
                        f"{self.s[i]:.3f}",
                        f"{self.x[i]:.3f}",
                        f"{self.y[i]:.3f}",
                        f"{self.lat[i]:.8f}",
                        f"{self.lon[i]:.8f}",
                        f"{self.kappa[i]:.8f}",
                        self.segment[i],
                    ]
                )

    @classmethod
    def from_csv(cls, path) -> "Track":
        import csv

        rows = list(csv.DictReader(open(path)))
        arr = lambda k: np.array([float(r[k]) for r in rows])  # noqa: E731
        lat = arr("lat")
        lon = arr("lon")
        return cls(
            s=arr("s_m"),
            x=arr("x_m"),
            y=arr("y_m"),
            kappa=arr("kappa_1pm"),
            lat=lat,
            lon=lon,
            segment=np.array([r["segment"] for r in rows]),
            origin=(float(lat.mean()), float(lon.mean())),
        )


def _dedupe(x: np.ndarray, y: np.ndarray, labels, tol: float = 0.05):
    """Drop consecutive points closer together than ``tol`` metres.

    splprep fails outright on repeated points, and OSM ways joined at a shared
    node routinely produce them.
    """
    keep = [0]
    for i in range(1, len(x)):
        if np.hypot(x[i] - x[keep[-1]], y[i] - y[keep[-1]]) > tol:
            keep.append(i)
    # also guard the wrap-around seam
    if np.hypot(x[keep[0]] - x[keep[-1]], y[keep[0]] - y[keep[-1]]) <= tol:
        keep.pop()
    idx = np.array(keep)
    return x[idx], y[idx], [labels[i] for i in idx]


def _presample(x: np.ndarray, y: np.ndarray, labels, step: float):
    """Linearly resample the closed raw polyline to uniform spacing.

    Mappers put nodes down where they feel like it: a 900 m straight gets eight
    of them, a chicane gets one every two metres. A smoothing spline distributes
    its residual budget *per point*, so with raw OSM spacing the straights --
    which need no help -- soak up the smoothing while the corners stay
    under-smoothed and keep their digitising kinks.

    Resampling to uniform spacing first makes the smoothing budget uniform *per
    metre of track*, which is what we actually want. The linear interpolation
    cuts corners very slightly, but at a few metres of spacing that bias is far
    below the noise we are trying to remove.
    """
    xc = np.append(x, x[0])
    yc = np.append(y, y[0])
    d = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(xc), np.diff(yc)))])
    total = float(d[-1])
    n = max(16, int(round(total / step)))
    t = np.arange(n) * (total / n)
    xs = np.interp(t, d, xc)
    ys = np.interp(t, d, yc)
    idx = np.clip(np.searchsorted(d, t, side="right") - 1, 0, len(x) - 1)
    return xs, ys, [labels[i] for i in idx]


def build_track(
    lat,
    lon,
    labels=None,
    ds: float = 1.0,
    sigma: float = 0.5,
    kappa_filter_m: float = 35.0,
    presample_m: float = 8.0,
    origin: tuple[float, float] | None = None,
) -> Track:
    """Build a :class:`Track` from a raw closed centreline in lat/lon.

    Parameters
    ----------
    ds
        Resampling step in metres. 1 m is plenty for a 4 km circuit and keeps
        the forward-Euler integration error negligible.
    sigma
        Assumed positional noise of the input points, in metres. This sets the
        spline smoothing factor as ``S = n * sigma**2``, which is the standard
        interpretation: the spline is allowed to miss each point by about
        ``sigma``. Raise it for a hand-traced centreline, lower it for a good
        GPS trace. **This is the single most consequential knob in the whole
        project** -- see docs/assumptions.md.
    presample_m
        Uniform spacing, in metres, imposed on the raw polyline before the
        spline is fitted. See :func:`_presample` for why this matters. Set to 0
        to fit the raw nodes directly.
    kappa_filter_m
        Length of a Savitzky-Golay window applied to kappa afterwards, in
        metres. Even a smoothing spline leaves visible ripple in the second
        derivative at the joins between OSM ways digitised by different people.
        Set to 0 to disable.
    """
    lat = np.asarray(lat, float)
    lon = np.asarray(lon, float)
    if labels is None:
        labels = [""] * len(lat)

    x, y, origin = to_local_xy(lat, lon, origin)
    x, y, labels = _dedupe(x, y, list(labels))
    n_raw = len(x)
    if presample_m and presample_m > 0:
        x, y, labels = _presample(x, y, labels, presample_m)
    n = len(x)

    # Close the ring explicitly; splprep's periodic mode wants that.
    xc = np.append(x, x[0])
    yc = np.append(y, y[0])

    smoothing = n * sigma**2
    tck, _ = splprep([xc, yc], s=smoothing, per=True, k=3)

    # --- resample at constant arc length ------------------------------------
    # The spline parameter u is not arc length, so walk a dense grid, build the
    # cumulative length, then invert it by interpolation.
    u_dense = np.linspace(0.0, 1.0, max(20000, 40 * n))
    xd, yd = splev(u_dense, tck)
    seg = np.hypot(np.diff(xd), np.diff(yd))
    s_dense = np.concatenate([[0.0], np.cumsum(seg)])
    total = float(s_dense[-1])

    n_out = int(round(total / ds))
    s_out = np.arange(n_out) * (total / n_out)
    u_out = np.interp(s_out, s_dense, u_dense)

    xs, ys = splev(u_out, tck)
    dx, dy = splev(u_out, tck, der=1)
    ddx, ddy = splev(u_out, tck, der=2)

    speed2 = dx * dx + dy * dy
    kappa = (dx * ddy - dy * ddx) / np.power(speed2, 1.5)

    if kappa_filter_m and kappa_filter_m > 2:
        window = int(round(kappa_filter_m / (total / n_out)))
        window = max(5, window | 1)  # odd, at least 5
        if window < n_out:
            # mode='wrap' keeps the filter periodic across the finish line
            kappa = savgol_filter(kappa, window, 2, mode="wrap")

    lat_out, lon_out = to_latlon(xs, ys, origin)

    # carry corner names across to the resampled grid by nearest raw point
    raw_s = np.interp(
        np.arange(len(x)),
        np.arange(len(x)),
        np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(y)))]),
    )
    raw_s = raw_s / raw_s[-1] * total
    seg_out = np.array([labels[int(np.argmin(np.abs(raw_s - sv)))] for sv in s_out])

    return Track(
        s=s_out,
        x=np.asarray(xs),
        y=np.asarray(ys),
        kappa=np.asarray(kappa),
        lat=lat_out,
        lon=lon_out,
        segment=seg_out,
        origin=origin,
        meta={
            "n_raw_points": n_raw,
            "n_fit_points": n,
            "sigma_m": sigma,
            "ds_m": ds,
            "kappa_filter_m": kappa_filter_m,
            "presample_m": presample_m,
            "length_m": total,
        },
    )


def rotate_to(track: Track, label: str) -> Track:
    """Rotate the arrays so s=0 sits at the first point of segment ``label``.

    Lap time does not care where the lap starts, but every plot and every
    corner-by-corner table does.
    """
    matches = np.flatnonzero(track.segment == label)
    if len(matches) == 0:
        return track
    # first index of the contiguous run that wraps earliest
    start = int(matches[0])
    if start == 0:
        return track
    roll = lambda a: np.roll(a, -start)  # noqa: E731
    s_new = np.arange(len(track.s)) * (track.meta.get("ds_m", 1.0))
    total = track.meta.get("length_m", float(track.s[-1]))
    s_new = np.arange(len(track.s)) * (total / len(track.s))
    return Track(
        s=s_new,
        x=roll(track.x),
        y=roll(track.y),
        kappa=roll(track.kappa),
        lat=roll(track.lat),
        lon=roll(track.lon),
        segment=roll(track.segment),
        origin=track.origin,
        meta=dict(track.meta),
    )
