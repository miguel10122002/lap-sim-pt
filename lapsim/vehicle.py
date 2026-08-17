"""Vehicle parameters.

v0 is a point mass. Five numbers describe it, and one of them does nothing yet
-- which is worth saying out loud rather than hiding.

**Mass does not affect the v0 lap time.** The car is grip-limited everywhere:
cornering gives ``m v^2 kappa = mu m g``, and the mass cancels. It is carried in
the model anyway because the moment aero arrives (v1) it stops cancelling --
downforce is a force, not an acceleration -- and in v2 the power-to-weight ratio
sets the straight-line performance. Keeping the field here makes that transition
a one-line change instead of a refactor.
"""

from __future__ import annotations

from dataclasses import dataclass

G = 9.80665


@dataclass
class Vehicle:
    """A point-mass car.

    Parameters
    ----------
    mass
        Kerb mass including driver, kg. Unused in v0 (see module docstring).
    mu
        Effective tyre-road friction coefficient. This is doing an enormous
        amount of work: it stands in for the tyre model, load sensitivity,
        camber, surface and temperature all at once. Road-legal performance
        tyres sit around 1.0-1.2; a warm track-day semi-slick 1.3-1.5; slicks
        1.5-1.8.
    ax_max
        Maximum longitudinal acceleration, m/s^2. Constant in v0, which is the
        crudest assumption in the model: a real car is traction-limited at low
        speed and power-limited at high speed, so a single number has to be an
        average over the speed range that matters.
    ax_brake
        Maximum braking deceleration, magnitude, m/s^2. Braking is closer to
        genuinely friction-limited than acceleration is, so ``mu * g`` is a
        defensible value here.
    v_max
        Top speed, m/s. Stands in for the drag-limited terminal velocity that
        v1/v2 will compute properly.
    name
        Free-text label used in plots and reports.
    """

    mass: float = 1400.0
    mu: float = 1.45
    ax_max: float = 5.5
    ax_brake: float = 13.0
    v_max: float = 78.0
    name: str = "generic sports car"

    @property
    def lateral_limit(self) -> float:
        """Peak lateral acceleration, m/s^2."""
        return self.mu * G

    def summary(self) -> str:
        return (
            f"{self.name}: m={self.mass:.0f} kg, mu={self.mu:.2f} "
            f"({self.lateral_limit / G:.2f} g lateral), "
            f"ax_max={self.ax_max:.1f} m/s^2, ax_brake={self.ax_brake:.1f} m/s^2 "
            f"({self.ax_brake / G:.2f} g), v_max={self.v_max * 3.6:.0f} km/h"
        )


#: A fast road/track sports car -- the reference car for the v0 sanity check.
SPORTS_CAR = Vehicle()

#: Deliberately slower, to check the model responds sensibly.
HOT_HATCH = Vehicle(
    mass=1300.0, mu=1.05, ax_max=3.4, ax_brake=10.0, v_max=64.0, name="hot hatch"
)

#: Roughly Formula Student class performance: light, huge grip, modest top speed.
FORMULA_STUDENT = Vehicle(
    mass=250.0, mu=1.65, ax_max=9.0, ax_brake=16.0, v_max=33.0, name="formula student"
)

CATALOGUE = {v.name: v for v in (SPORTS_CAR, HOT_HATCH, FORMULA_STUDENT)}
