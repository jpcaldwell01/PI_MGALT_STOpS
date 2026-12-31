"""Equations of motion in polar coordinates.

Trajectory states are radius [DU], angle [deg], radial and tangential velocity [DU/TU]
and mass [kg]. Thrust is a force in kg*DU/TU^2 and mass flow is in kg/TU.
"""

import math

SMALLEST_COSTATE = 1e-15
SMALLEST_RADIUS = 1e-9


def _limited(costate):
    if costate == 0:
        return SMALLEST_COSTATE
    if costate > 1:
        return 1
    if costate < -1:
        return -1
    return costate


def indirect_rates(t, state, mu, thrust, mass_flow):
    """Derivative of 3 costates and the trajectory state, for ``solve_ivp``.

    The first two costates give the thrust direction.
    Raises ArithmeticError when the state is not a number.
    """
    l1, l2, l3, radius, _, v_rad, v_tan, mass = state
    l1, l2, l3 = _limited(l1), _limited(l2), _limited(l3)
    if radius <= SMALLEST_RADIUS:
        radius = SMALLEST_RADIUS

    norm = math.sqrt(l1**2 + l2**2)
    cos_phi, sin_phi = -l2 / norm, -l1 / norm
    angle_rate = v_tan / radius * 180 / 3.14159
    if math.isnan(norm) or math.isnan(angle_rate):
        raise ArithmeticError("the trajectory state is not a number")

    return [
        -l3 + v_tan * l2 / radius,
        (-2 * v_tan * l1 + v_rad * l2) / radius,
        (v_tan**2 * l1 - v_rad * v_tan * l2) / radius**2 - 2 * mu * l1 / radius**3,
        v_rad,
        angle_rate,
        v_tan**2 / radius - mu / radius**2 + thrust * sin_phi / mass,
        -v_rad * v_tan / radius + thrust * cos_phi / mass,
        -mass_flow,
    ]


def direct_rates(state, t, mu, thrust, sin_phi, cos_phi, mass_flow):
    """Derivative of the trajectory state for a constant thrust and thrust angle, for ``odeint``."""
    radius, _, v_rad, v_tan, mass = state
    return [
        v_rad,
        v_tan / radius * 180 / math.pi,
        v_tan**2 / radius - mu / radius**2 + thrust * sin_phi / mass,
        -v_rad * v_tan / radius + thrust * cos_phi / mass,
        -mass_flow,
    ]
