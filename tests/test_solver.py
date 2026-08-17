"""Tests against cases with a closed-form answer.

A lap simulator produces a plausible-looking number for almost any bug you can
put in it, so "the plot looks right" is not evidence. These are the cases where
the answer is known exactly.
"""

from __future__ import annotations

import numpy as np
import pytest

from lapsim.solver import solve
from lapsim.track import Track
from lapsim.vehicle import G, Vehicle


def circle_track(R: float = 50.0, ds: float = 1.0) -> Track:
    """A perfect circle of radius R -- constant curvature, exact answers."""
    L = 2.0 * np.pi * R
    n = int(round(L / ds))
    s = np.arange(n) * (L / n)
    th = s / R
    return Track(
        s=s,
        x=R * np.cos(th),
        y=R * np.sin(th),
        kappa=np.full(n, 1.0 / R),
        lat=np.zeros(n),
        lon=np.zeros(n),
        segment=np.array([""] * n),
        origin=(0.0, 0.0),
        meta={"length_m": L, "ds_m": L / n},
    )


def ring_with_corner(
    R_corner: float = 40.0,
    corner_len: int = 60,
    straight_len: int = 900,
    ds: float = 1.0,
) -> Track:
    """A ring of one constant-radius corner joined to one straight.

    Not a physically realisable shape -- curvature jumps discontinuously -- but
    the solver only ever reads kappa(s), so it is a perfectly valid test track
    and it puts the car in a corner *and* on the throttle at the same point.
    """
    n = corner_len + straight_len
    s = np.arange(n) * ds
    kappa = np.zeros(n)
    kappa[:corner_len] = 1.0 / R_corner
    return Track(
        s=s,
        x=s,
        y=np.zeros(n),
        kappa=kappa,
        lat=np.zeros(n),
        lon=np.zeros(n),
        segment=np.array([""] * n),
        origin=(0.0, 0.0),
        meta={"length_m": n * ds, "ds_m": ds},
    )


class TestSkidpad:
    """Constant radius: v = sqrt(mu g R), lap time = 2 pi R / v."""

    @pytest.mark.parametrize("R", [15.0, 50.0, 200.0])
    @pytest.mark.parametrize("mu", [0.9, 1.45, 1.7])
    def test_speed_and_time(self, R, mu):
        track = circle_track(R)
        car = Vehicle(mu=mu, v_max=200.0, ax_max=5.0, ax_brake=12.0)
        res = solve(track, car)

        v_expected = np.sqrt(mu * G * R)
        assert np.allclose(res.v, v_expected, rtol=1e-9)

        t_expected = 2.0 * np.pi * R / v_expected
        assert res.lap_time == pytest.approx(t_expected, rel=1e-6)

    def test_lateral_acceleration_is_exactly_the_limit(self):
        track = circle_track(60.0)
        car = Vehicle(mu=1.3, v_max=200.0)
        res = solve(track, car)
        assert np.allclose(np.abs(res.ay), 1.3 * G, rtol=1e-9)

    def test_no_longitudinal_acceleration_at_steady_state(self):
        track = circle_track(60.0)
        res = solve(track, Vehicle(mu=1.3, v_max=200.0))
        assert np.allclose(res.ax, 0.0, atol=1e-9)


class TestMassInvariance:
    """v0 is grip-limited everywhere, so mass must cancel exactly."""

    def test_mass_does_not_change_lap_time(self):
        track = circle_track(80.0)
        base = Vehicle(mass=900.0, mu=1.4, v_max=200.0)
        heavy = Vehicle(mass=2100.0, mu=1.4, v_max=200.0)
        assert solve(track, base).lap_time == pytest.approx(
            solve(track, heavy).lap_time, rel=1e-12
        )


class TestForwardIntegration:
    """Check the accel/brake passes reproduce v^2 = v0^2 + 2 a s."""

    def _ring_with_slow_point(self, R_corner=20.0, n=3000, ds=1.0):
        s = np.arange(n) * ds
        kappa = np.zeros(n)
        kappa[0] = 1.0 / R_corner  # a single tight point at index 0
        return Track(
            s=s,
            x=s,
            y=np.zeros(n),
            kappa=kappa,
            lat=np.zeros(n),
            lon=np.zeros(n),
            segment=np.array([""] * n),
            origin=(0.0, 0.0),
            meta={"length_m": n * ds, "ds_m": ds},
        )

    def test_acceleration_out_of_the_corner(self):
        track = self._ring_with_slow_point(R_corner=20.0)
        car = Vehicle(mu=1.0, ax_max=4.0, ax_brake=100.0, v_max=1e4)
        res = solve(track, car)

        v0 = np.sqrt(1.0 * G * 20.0)
        # a little way past the corner, before braking for the next lap matters
        for i in (10, 50, 200, 800):
            expected = np.sqrt(v0**2 + 2.0 * 4.0 * i)
            assert res.v[i] == pytest.approx(expected, rel=1e-9)

    def test_braking_into_the_corner(self):
        track = self._ring_with_slow_point(R_corner=20.0)
        car = Vehicle(mu=1.0, ax_max=100.0, ax_brake=6.0, v_max=1e4)
        res = solve(track, car)

        v0 = np.sqrt(1.0 * G * 20.0)
        n = len(track.s)
        for back in (10, 50, 200):
            expected = np.sqrt(v0**2 + 2.0 * 6.0 * back)
            assert res.v[(n - back) % n] == pytest.approx(expected, rel=1e-9)

    def test_corner_speed_is_respected(self):
        track = self._ring_with_slow_point(R_corner=20.0)
        res = solve(track, Vehicle(mu=1.0, ax_max=4.0, ax_brake=6.0, v_max=1e4))
        assert res.v[0] == pytest.approx(np.sqrt(1.0 * G * 20.0), rel=1e-9)
        assert res.v[0] == res.v.min()


class TestTopSpeedCap:
    def test_v_max_is_never_exceeded(self):
        track = circle_track(5000.0)  # effectively straight
        car = Vehicle(mu=1.5, v_max=70.0, ax_max=6.0)
        res = solve(track, car)
        assert res.v.max() <= 70.0 + 1e-9
        assert res.lap_time == pytest.approx(2 * np.pi * 5000.0 / 70.0, rel=1e-6)


class TestFrictionEllipse:
    """The coupled model can only ever be slower than the uncoupled one."""

    def test_coupling_costs_time(self):
        track = circle_track(45.0)
        car = Vehicle(mu=1.4, ax_max=5.0, ax_brake=12.0, v_max=90.0)
        t_free = solve(track, car, combined=False).lap_time
        t_coupled = solve(track, car, combined=True).lap_time
        assert t_coupled >= t_free

    def test_uncoupled_uses_full_longitudinal_grip_while_cornering(self):
        """The v0 g-g envelope is a box, not a circle -- assert it explicitly.

        Needs a track where the car is cornering *and* changing speed at the
        same time; on a constant-radius circle it just sits at steady state.
        """
        track = ring_with_corner(R_corner=40.0, corner_len=60, straight_len=900)
        car = Vehicle(mu=1.4, ax_max=5.0, ax_brake=12.0, v_max=90.0)
        res = solve(track, car, combined=False)

        total = np.hypot(res.ax, res.ay)
        # at the corner exit: full lateral grip used, and still accelerating
        assert total.max() > car.lateral_limit * 1.02

        # and the coupled model must never leave the friction circle
        res_c = solve(track, car, combined=True)
        assert np.hypot(res_c.ax, res_c.ay).max() <= car.lateral_limit * 1.02


class TestConvergence:
    """Result must not depend on the resampling step, within reason."""

    def test_step_independence(self):
        car = Vehicle(mu=1.4, ax_max=5.0, ax_brake=12.0, v_max=90.0)
        t1 = solve(circle_track(60.0, ds=2.0), car).lap_time
        t2 = solve(circle_track(60.0, ds=0.5), car).lap_time
        assert t1 == pytest.approx(t2, rel=1e-6)
