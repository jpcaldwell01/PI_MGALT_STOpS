"""The solvers' equations of motion, flown for any gravity, thrust and time.

The benchmarks and their tests call the package's propagators only here. When those move or change, this
is the only file to follow.
"""

import math
from typing import NamedTuple

import numpy as np

from mgalt_stops.ephemeris.constants import SUN_MU
from mgalt_stops.ephemeris.two_body import propagate
from mgalt_stops.solvers import direct, indirect

TOLERANCE = direct.TOLERANCE
UNIT = 1.496e8  # km, of the orbits given to ``fly_planet``


class Arc(NamedTuple):
    """Polar state. The angle is in degrees, everything else in the units of the caller."""

    radius: float
    angle: float
    v_rad: float
    v_tan: float
    mass: float


CIRCULAR = Arc(1.0, 0.0, 0.0, 1.0, 1.0)


def fly_direct(start, time, thrust=0.0, angle=0.0, mass_flow=0.0, mu=1.0):
    """Constant thrust at ``angle`` [deg] from the local horizontal."""
    angle = math.radians(angle)
    constants = mu, thrust, math.sin(angle), math.cos(angle), mass_flow, 0.0
    state = np.array(start, float)
    solved, _ = direct._advance(constants, state, time, direct.FIRST_STEP)
    return Arc(*state) if solved else Arc(*[math.nan] * 5)


def fly_indirect(costates, start, time, thrust=0.0, mass_flow=0.0, mu=1.0):
    """Thrust steered by the costates of the radial velocity, the tangential velocity and the radius."""
    state = np.array([*costates, *start], float)
    solved, _ = indirect._advance_free((mu, thrust, mass_flow, 0.0), state, time, indirect.FIRST_STEP)
    return Arc(*state[3:]) if solved else Arc(*[math.nan] * 5)


def fly_planet(start, time):
    """Two-body motion as in the ephemeris. Position and velocity in a plane, for a gravity of 1."""
    speed = math.sqrt(SUN_MU / UNIT)
    x, y, vx, vy = start
    end = propagate(np.array([x * UNIT, y * UNIT, 0, vx * speed, vy * speed, 0]), time * UNIT / speed)
    return np.array([*end[:2] / UNIT, *end[3:5] / speed])
