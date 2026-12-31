"""The search for the place where a costate reaches its limit, with costates that grow in a known way."""

import numpy as np
import pytest

from mgalt_stops.numerics.compiled import generic
from mgalt_stops.numerics.integrator import STAGES, runge_kutta_step
from mgalt_stops.solvers.costate_limits import OVERSHOOT, find_limit

ALL_BETWEEN = (0.0, 0.0, 0.0)


@generic
def exponential(state, constants, derivative):
    """The first costate moves away from ``constants[1]`` with the rate ``constants[0]``."""
    derivative[:] = 0
    derivative[0] = constants[0] * (state[0] - constants[1])


@pytest.mark.parametrize("sign", [-1, 1])
@pytest.mark.parametrize("rate", [0.01, 1.0, 10.0, 40.0])
def test_step_ends_just_behind_the_limit(rate, sign):
    found = 0
    for first in (-0.99, 0.0, 0.9, 1 - 1e-6):
        for gap in (1e-6, 1e-3, 1.0):
            for step in (0.1, 3.0):
                constants = (rate, sign * (first - gap), 0.0, ALL_BETWEEN)
                state, new, check = np.zeros(8), np.empty(8), np.empty(8)
                slopes = np.empty((STAGES + 1, 8))
                state[0] = sign * first
                exponential(state, constants, slopes[0])
                runge_kutta_step(exponential, constants, state, step, slopes, new)
                exponential(new, constants, slopes[STAGES])
                passes = abs(new[0]) > 1

                taken = find_limit(exponential, constants, state, step, slopes, new)

                # The state must belong to the returned step
                runge_kutta_step(exponential, constants, state, taken, slopes, check)
                np.testing.assert_array_equal(new, check)
                if passes:
                    assert 0 < taken <= step
                    assert -1e-15 <= abs(new[0]) - 1 <= OVERSHOOT * (1 + 1e-6)
                    found += 1
                else:
                    assert taken == step
    assert found > 0
