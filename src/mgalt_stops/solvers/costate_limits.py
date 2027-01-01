"""Finds where a costate of the indirect solver reaches its limit of -1 or 1.

The equations of motion have a kink there. An integration step across it would have a larger error
than the estimate shows, so a step has to end at the limit.
"""

import math

import numpy as np

from mgalt_stops.numerics.compiled import generic
from mgalt_stops.numerics.integrator import runge_kutta_step

# A step ends at most this far behind the limit. The error in the state is about its square, or its
# power of 1.5 for a costate that only touches the limit.
OVERSHOOT = 1e-8
MOST_TRIES = 100  # usually about 5 are enough
NEAR = 0.05  # a costate that peaks within a step is looked at more closely this far before the limit


@generic
def _beyond(costate, side):
    """How far a costate has left its side, negative if it has not. Also the sign of its growth there."""
    if side == 0:
        return abs(costate) - 1, math.copysign(1.0, costate)
    return 1 - side * costate, -side


@generic
def _furthest_beyond(state, sides):
    """The largest ``_beyond`` of the three costates."""
    return max(_beyond(state[0], sides[0])[0], _beyond(state[1], sides[1])[0], _beyond(state[2], sides[2])[0])


@generic
def find_limit(rates, constants, state, step, slopes, new):
    """Size of the step that ends where the first costate passes a limit, or ``step`` if none does.

    See ``numerics.integrator.integrate``. Puts the state after that step in ``new``.
    """
    sides = constants[3]
    end = _find_peak(rates, constants, state, step, slopes, new)
    if end == 0:
        if not _furthest_beyond(new, sides) > 0:
            return step
        end = step

    # Regula falsi with the Illinois rule, for the place OVERSHOOT / 2 behind the limit
    start = 0.0
    before = _furthest_beyond(state, sides) - OVERSHOOT / 2
    runge_kutta_step(rates, constants, state, end, slopes, new)
    behind = _furthest_beyond(new, sides) - OVERSHOOT / 2
    if behind <= OVERSHOOT / 2:
        return end
    last = 0
    for _ in range(MOST_TRIES):
        middle = (start * behind - end * before) / (behind - before)
        runge_kutta_step(rates, constants, state, middle, slopes, new)
        value = _furthest_beyond(new, sides) - OVERSHOOT / 2
        if abs(value) <= OVERSHOOT / 2:
            return middle
        # The rule halves a value whose side has not moved twice in a row, so ``before`` and
        # ``behind`` are only weights and must not decide whether the search is over
        if value > 0:
            end, behind = middle, value
            before = before / 2 if last == 1 else before
            last = 1
        else:
            start, before = middle, value
            behind = behind / 2 if last == -1 else behind
            last = -1
    runge_kutta_step(rates, constants, state, end, slopes, new)
    return end


@generic
def _find_peak(rates, constants, state, step, slopes, new):
    """Time at which a costate is beyond a limit within the step though it is back at its end, or 0."""
    sides = constants[3]
    for i in range(3):
        beyond, sign = _beyond(state[i], sides[i])
        growth = sign * slopes[0, i] * step  # per step
        growth_end = sign * slopes[-1, i] * step
        if not (growth > 0 > growth_end):
            continue
        # The height of a parabola with these slopes
        share = growth / (growth - growth_end)
        if beyond + growth * share / 2 < -NEAR:
            continue
        probe, slope = np.empty(len(state)), np.empty(len(state))
        for _ in range(3):
            runge_kutta_step(rates, constants, state, step * share, slopes, probe)
            if _beyond(probe[i], sides[i])[0] > OVERSHOOT:
                return step * share
            rates(probe, constants, slope)
            here = sign * slope[i] * step
            share += share * here / (growth - here) if growth != here else 0.0
            if not 0 < share < 1:
                break
    return 0.0
