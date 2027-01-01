"""Equations of motion in polar coordinates.

Trajectory states are radius [DU], angle [deg], radial and tangential velocity [DU/TU] and mass [kg]. Thrust is a force
in kg*DU/TU^2 and mass flow is in kg/TU. The thrust angle phi counts from the local horizontal, and is positive away
from the Sun. All functions fill in the derivative, as ``numerics.integrator`` needs it.

The functions with ``solar`` in their name are for thrust from solar power. The thrust and mass flow in their
``constants`` are those at 1 DU, and one more constant comes from ``engine.solar_parts``. The equations of the costates
leave the change of the thrust with the radius out, as in MATLAB.
"""

import math

from mgalt_stops.numerics.compiled import compiled
from mgalt_stops.solvers.engine import solar_engine

SMALLEST_COSTATE = 1e-15
SMALLEST_RADIUS = 1e-9


@compiled
def costate_side(costate):
    """Which limit a costate is beyond: -1, 1, or 0 if it lies between them."""
    if costate > 1:
        return 1.0
    return -1.0 if costate < -1 else 0.0


@compiled
def _limited(costate, side):
    """A costate as the equations see it: its limit if it is beyond one, and never exactly 0."""
    if side != 0:
        return side
    return SMALLEST_COSTATE if costate == 0 else costate


@compiled
def indirect_rates(state, constants, derivative):
    """Derivative of 3 costates and the trajectory state.

    The first two costates give the thrust direction. The equations use costates limited to -1 to 1.
    ``constants`` are the gravitational parameter, the thrust, the mass flow, and the ``costate_side``
    of each costate, which must not change within an integration step.
    """
    mu, thrust, mass_flow, (side1, side2, side3) = constants
    costates = _limited(state[0], side1), _limited(state[1], side2), _limited(state[2], side3)
    radius = SMALLEST_RADIUS if state[3] <= SMALLEST_RADIUS else state[3]
    _steered_rates(costates, radius, state, mu, thrust, mass_flow, 3.14159, derivative)


@compiled
def free_costate_rates(state, constants, derivative):
    """Like ``indirect_rates``, with costates of any size. ``constants`` are the first three of those.

    From LT_IN_FSM_2D_EOM.m, after Conway, Spacecraft Trajectory Optimization (2010).
    """
    mu, thrust, mass_flow = constants
    _steered_rates((state[0], state[1], state[2]), state[3], state, mu, thrust, mass_flow, math.pi, derivative)


@compiled
def _steered_rates(costates, radius, state, mu, thrust, mass_flow, pi, derivative):
    """The equations of the Indirect Method, Eqs. 2.3 to 2.7 of the thesis, and the motion of the spacecraft.

    ``costates`` and ``radius`` are those that the equations use, which can differ from the ones in ``state``. ``pi``
    turns the angle into degrees: the original uses 3.14159 for the missions with flybys.
    """
    l1, l2, l3 = costates
    v_rad, v_tan, mass = state[5], state[6], state[7]
    norm = math.sqrt(l1**2 + l2**2)
    cos_phi, sin_phi = -l2 / norm, -l1 / norm

    derivative[0] = -l3 + v_tan * l2 / radius
    derivative[1] = (-2 * v_tan * l1 + v_rad * l2) / radius
    derivative[2] = (v_tan**2 * l1 - v_rad * v_tan * l2) / radius**2 - 2 * mu * l1 / radius**3
    derivative[3] = v_rad
    derivative[4] = v_tan / radius * 180 / pi
    derivative[5] = v_tan**2 / radius - mu / radius**2 + thrust * sin_phi / mass
    derivative[6] = -v_rad * v_tan / radius + thrust * cos_phi / mass
    derivative[7] = -mass_flow


@compiled
def direct_rates(state, constants, derivative):
    """Derivative of the trajectory state for a constant thrust and thrust angle.

    ``constants`` are the gravitational parameter, the thrust, the sine and cosine of its angle
    from the local horizontal, and the mass flow.
    """
    mu, thrust, sin_phi, cos_phi, mass_flow = constants
    radius, v_rad, v_tan, mass = state[0], state[2], state[3], state[4]

    derivative[0] = v_rad
    derivative[1] = v_tan / radius * 180 / math.pi
    derivative[2] = v_tan**2 / radius - mu / radius**2 + thrust * sin_phi / mass
    derivative[3] = -v_rad * v_tan / radius + thrust * cos_phi / mass
    derivative[4] = -mass_flow


@compiled
def solar_indirect_rates(state, constants, derivative):
    """``indirect_rates`` for an engine that runs on solar power."""
    mu, thrust, mass_flow, sides, solar = constants
    thrust, mass_flow = solar_engine(state[3], thrust, mass_flow, solar)
    indirect_rates(state, (mu, thrust, mass_flow, sides), derivative)


@compiled
def solar_free_costate_rates(state, constants, derivative):
    """``free_costate_rates`` for an engine that runs on solar power."""
    mu, thrust, mass_flow, solar = constants
    thrust, mass_flow = solar_engine(state[3], thrust, mass_flow, solar)
    free_costate_rates(state, (mu, thrust, mass_flow), derivative)


@compiled
def solar_direct_rates(state, constants, derivative):
    """``direct_rates`` for an engine that runs on solar power."""
    mu, thrust, sin_phi, cos_phi, mass_flow, solar = constants
    thrust, mass_flow = solar_engine(state[0], thrust, mass_flow, solar)
    direct_rates(state, (mu, thrust, sin_phi, cos_phi, mass_flow), derivative)
