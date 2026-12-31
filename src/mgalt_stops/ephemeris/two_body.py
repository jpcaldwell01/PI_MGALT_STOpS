"""Two-body motion around the Sun."""

import numpy as np

from mgalt_stops.ephemeris.constants import SUN_MU
from mgalt_stops.numerics.compiled import compiled
from mgalt_stops.numerics.integrator import integrate, sample
from mgalt_stops.numerics.vectors import norm

TOLERANCE = 1e-11  # relative


@compiled
def two_body_rates(state, mu, derivative):
    """Derivative of [x, y, z, vx, vy, vz] in km and km/s. ``mu`` in km^3/s^2."""
    r = norm(state[:3])
    for i in range(3):
        derivative[i] = state[3 + i]
        derivative[3 + i] = -mu * state[i] / r**3


@compiled
def propagate(state, seconds):
    """State [km, km/s] after a time of two-body motion, which may be negative."""
    state = state.copy()
    # Planets move so little between two samples of the ephemeris that a single step is enough
    integrate(two_body_rates, SUN_MU, state, seconds, abs(seconds), TOLERANCE)
    return state


@compiled
def orbit(state, seconds, count):
    """States at ``count`` equal time steps of two-body motion, for plots."""
    samples = np.empty((count, 6))
    sample(two_body_rates, SUN_MU, state.copy(), seconds, seconds / count, TOLERANCE, samples)
    return samples
