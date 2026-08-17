"""The v0 quasi-steady-state lap time solver.

The algorithm, which is the same one every lap simulator uses and is worth
internalising:

1. **Lateral limit.** At every point, the fastest you can go is set by the
   corner radius: ``m v^2 kappa = mu m g``, so ``v = sqrt(mu g / kappa)``.
   This profile is physically impossible on its own -- it jumps discontinuously
   from a hairpin to a straight, which would need infinite acceleration.
2. **Forward pass.** Start from the slowest point on the lap and integrate
   forward with the available longitudinal acceleration, clipping to the
   lateral limit. This enforces "you cannot leave a corner faster than you can
   accelerate out of it".
3. **Backward pass.** The same thing in reverse with braking. This enforces
   "you must already be slow enough by the time you arrive".
4. **Final profile** is the point-by-point minimum of the three.
5. **Lap time** is ``integral ds / v(s)``.

Starting both passes at the *global* minimum of the lateral limit is what makes
a single lap around the loop exact rather than iterative: no point on the track
can force the slowest corner slower still, so that point is a fixed point of
both passes and the wrap-around is consistent after one sweep.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .track import Track
from .vehicle import G, Vehicle


@dataclass
class Result:
    """Output of a lap simulation."""

    s: np.ndarray
    v: np.ndarray
    #: cumulative time at each point, seconds
    t: np.ndarray
    lap_time: float
    v_lateral: np.ndarray
    v_forward: np.ndarray
    v_backward: np.ndarray
    #: longitudinal acceleration actually used, m/s^2 (signed)
    ax: np.ndarray
    #: lateral acceleration, m/s^2
    ay: np.ndarray
    track: Track
    vehicle: Vehicle

    @property
    def v_kmh(self) -> np.ndarray:
        return self.v * 3.6

    def format_time(self) -> str:
        m, sec = divmod(self.lap_time, 60.0)
        return f"{int(m)}:{sec:06.3f}"

    def segment_table(self) -> list[tuple[str, float, float, float, float]]:
        """Time, min speed, max speed and length per named track segment.

        Returns rows of ``(name, length_m, time_s, v_min_kmh, v_max_kmh)`` in
        the order they are encountered on the lap.
        """
        names = self.track.segment
        dt = np.diff(self.t, append=self.t[-1] + (self.t[-1] - self.t[-2]))
        ds = self.track.ds

        rows = []
        i = 0
        n = len(names)
        while i < n:
            j = i
            while j + 1 < n and names[j + 1] == names[i]:
                j += 1
            sl = slice(i, j + 1)
            rows.append(
                (
                    names[i] or "(unnamed)",
                    float(ds[sl].sum()),
                    float(dt[sl].sum()),
                    float(self.v[sl].min() * 3.6),
                    float(self.v[sl].max() * 3.6),
                )
            )
            i = j + 1
        return rows


def _limit_lateral(track: Track, vehicle: Vehicle) -> np.ndarray:
    kappa = np.abs(track.kappa)
    with np.errstate(divide="ignore", invalid="ignore"):
        v = np.sqrt(vehicle.lateral_limit / kappa)
    v = np.where(np.isfinite(v), v, np.inf)
    return np.minimum(v, vehicle.v_max)


def _available_ax(v, kappa, vehicle: Vehicle, limit: float, combined: bool) -> float:
    """Longitudinal acceleration available at speed ``v`` on curvature ``kappa``.

    With ``combined=False`` (the v0 default) longitudinal and lateral grip are
    treated as independent budgets -- you can brake at 100% while cornering at
    100%. That is not true, and fixing it is what v3 is for; it is available
    here as an option so the difference can be measured rather than asserted.
    """
    if not combined:
        return limit
    a_lat = v * v * abs(kappa)
    cap = vehicle.lateral_limit
    spare = 1.0 - min(1.0, (a_lat / cap) ** 2)
    return min(limit, cap * np.sqrt(spare))


def _sweep(
    v_limit: np.ndarray,
    kappa: np.ndarray,
    ds: np.ndarray,
    vehicle: Vehicle,
    limit: float,
    forward: bool,
    combined: bool,
) -> np.ndarray:
    """Integrate a speed profile once around the closed lap."""
    n = len(v_limit)
    v = v_limit.copy()
    start = int(np.argmin(v_limit))

    for k in range(n):
        if forward:
            i = (start + k) % n
            j = (i + 1) % n
            step = ds[i]
        else:
            i = (start - k) % n
            j = (i - 1) % n
            step = ds[j]

        if not np.isfinite(v[i]):
            continue
        a = _available_ax(v[i], kappa[i], vehicle, limit, combined)
        cand = np.sqrt(max(v[i] * v[i] + 2.0 * a * step, 0.0))
        if cand < v[j]:
            v[j] = cand
    return v


def solve(track: Track, vehicle: Vehicle, combined: bool = False) -> Result:
    """Run the three-pass solver.

    Parameters
    ----------
    combined
        If True, couple longitudinal and lateral grip through a friction
        ellipse. Off by default -- v0 is deliberately the uncoupled model, so
        that v3 has something to be measured against.
    """
    kappa = np.abs(track.kappa)
    ds = track.ds

    v_lat = _limit_lateral(track, vehicle)
    if not np.all(np.isfinite(v_lat)):
        raise ValueError("lateral limit is unbounded; set vehicle.v_max")

    v_fwd = _sweep(v_lat, kappa, ds, vehicle, vehicle.ax_max, True, combined)
    v_bwd = _sweep(v_lat, kappa, ds, vehicle, vehicle.ax_brake, False, combined)
    v = np.minimum(v_fwd, v_bwd)

    # Time across each segment, assuming constant acceleration over ds. For a
    # uniform-acceleration step, dt = 2 ds / (v_i + v_i+1) exactly.
    v_next = np.roll(v, -1)
    dt = 2.0 * ds / (v + v_next)
    lap_time = float(dt.sum())
    t = np.concatenate([[0.0], np.cumsum(dt)[:-1]])

    ax = (v_next**2 - v**2) / (2.0 * ds)
    ay = v * v * track.kappa

    return Result(
        s=track.s,
        v=v,
        t=t,
        lap_time=lap_time,
        v_lateral=v_lat,
        v_forward=v_fwd,
        v_backward=v_bwd,
        ax=ax,
        ay=ay,
        track=track,
        vehicle=vehicle,
    )
