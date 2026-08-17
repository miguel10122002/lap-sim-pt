"""Geometry tests: the curvature pipeline against shapes with known kappa."""

from __future__ import annotations

import numpy as np
import pytest

from lapsim.geo import to_latlon, to_local_xy
from lapsim.track import build_track


def circle_latlon(R_m: float, n: int = 400, lat0: float = 38.75, lon0: float = -9.39):
    """n points on a circle of radius R_m metres, returned as lat/lon."""
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    x = R_m * np.cos(th)
    y = R_m * np.sin(th)
    return to_latlon(x, y, (lat0, lon0))


class TestGeoRoundTrip:
    def test_projection_round_trip(self):
        lat = np.array([38.75, 38.7512, 38.7488])
        lon = np.array([-9.39, -9.3925, -9.3875])
        x, y, origin = to_local_xy(lat, lon)
        lat2, lon2 = to_latlon(x, y, origin)
        assert np.allclose(lat, lat2, atol=1e-12)
        assert np.allclose(lon, lon2, atol=1e-12)

    def test_scale_is_metres(self):
        """0.001 deg of latitude is ~111 m."""
        x, y, _ = to_local_xy([38.750, 38.751], [-9.39, -9.39])
        assert np.hypot(x[1] - x[0], y[1] - y[0]) == pytest.approx(111.2, abs=0.5)


class TestCircleCurvature:
    """A circle of radius R must come back with kappa = 1/R and length 2 pi R."""

    @pytest.mark.parametrize("R", [40.0, 150.0, 600.0])
    def test_curvature_and_length(self, R):
        lat, lon = circle_latlon(R)
        track = build_track(lat, lon, ds=1.0, sigma=0.02, kappa_filter_m=0.0,
                            presample_m=2.0)

        assert track.length == pytest.approx(2 * np.pi * R, rel=2e-3)
        assert np.mean(np.abs(track.kappa)) == pytest.approx(1.0 / R, rel=5e-3)
        # a circle has no curvature variation; what is left is the ripple from
        # pre-resampling the circle into a polygon, so judge it relatively
        assert np.std(track.kappa) < 0.05 * np.mean(np.abs(track.kappa))

    def test_direction_sign(self):
        """Counter-clockwise input must give positive curvature."""
        lat, lon = circle_latlon(100.0)
        track = build_track(lat, lon, sigma=0.02, kappa_filter_m=0.0, presample_m=2.0)
        assert track.direction == "counter-clockwise"
        assert np.mean(track.kappa) > 0

        track_cw = build_track(lat[::-1], lon[::-1], sigma=0.02,
                               kappa_filter_m=0.0, presample_m=2.0)
        assert track_cw.direction == "clockwise"
        assert np.mean(track_cw.kappa) < 0


class TestResampling:
    def test_uniform_spacing(self):
        lat, lon = circle_latlon(200.0)
        track = build_track(lat, lon, ds=1.0, sigma=0.02, presample_m=2.0)
        step = np.diff(track.s)
        assert np.allclose(step, step[0], rtol=1e-9)
        assert step[0] == pytest.approx(1.0, rel=1e-2)

    def test_ds_parameter_is_respected(self):
        lat, lon = circle_latlon(200.0)
        for ds in (0.5, 2.0, 5.0):
            track = build_track(lat, lon, ds=ds, sigma=0.02, presample_m=2.0)
            assert np.diff(track.s)[0] == pytest.approx(ds, rel=2e-2)


class TestSmoothingRejectsNoise:
    """The whole point of the smoothing spline: noise must not invent corners."""

    def test_noise_does_not_create_fake_curvature(self):
        rng = np.random.default_rng(0)
        R = 500.0
        lat, lon = circle_latlon(R, n=300)
        x, y, origin = to_local_xy(lat, lon)
        # 1 m of independent positional noise on every node
        x = x + rng.normal(0, 1.0, x.shape)
        y = y + rng.normal(0, 1.0, y.shape)
        lat_n, lon_n = to_latlon(x, y, origin)

        noisy = build_track(lat_n, lon_n, sigma=1.0, kappa_filter_m=35.0,
                            presample_m=8.0)
        # without smoothing, 1 m noise over a ~10 m baseline fakes R ~ 50 m
        raw = build_track(lat_n, lon_n, sigma=0.001, kappa_filter_m=0.0,
                          presample_m=0.0)

        assert raw.radius.min() < 100.0, "expected the unsmoothed fit to be junk"
        assert noisy.radius.min() > 200.0, "smoothing failed to reject the noise"
        assert np.mean(np.abs(noisy.kappa)) == pytest.approx(1.0 / R, rel=0.25)
