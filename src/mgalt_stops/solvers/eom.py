"""Equations of motion in polar coordinates.

Trajectory states are radius [DU], angle [deg], radial and tangential velocity [DU/TU]
and mass [kg]. Thrust is a force in kg*DU/TU^2 and mass flow is in kg/TU.
All functions fill in the derivative, as ``numerics.integrator`` needs it.
"""

import math

from mgalt_stops.numerics.compiled import compiled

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
    l1, l2, l3 = _limited(state[0], side1), _limited(state[1], side2), _limited(state[2], side3)
    radius, v_rad, v_tan, mass = state[3], state[5], state[6], state[7]
    if radius <= SMALLEST_RADIUS:
        radius = SMALLEST_RADIUS
    norm = math.sqrt(l1**2 + l2**2)
    cos_phi, sin_phi = -l2 / norm, -l1 / norm

    derivative[0] = -l3 + v_tan * l2 / radius
    derivative[1] = (-2 * v_tan * l1 + v_rad * l2) / radius
    derivative[2] = (v_tan**2 * l1 - v_rad * v_tan * l2) / radius**2 - 2 * mu * l1 / radius**3
    derivative[3] = v_rad
    derivative[4] = v_tan / radius * 180 / 3.14159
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
