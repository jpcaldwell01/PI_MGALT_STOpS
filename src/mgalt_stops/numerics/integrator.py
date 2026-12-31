"""Adaptive integration of equations of motion that do not depend on time.

Method: DOP853, the explicit Runge-Kutta method of order 8 by Dormand and Prince with the error
estimate of orders 5 and 3 and the step control of Hairer, Norsett and Wanner, Solving Ordinary
Differential Equations I, sections II.4, II.5 and II.10. SciPy's ``solve_ivp`` offers the same method.
"""

import math

import numpy as np

from mgalt_stops.numerics import dop853
from mgalt_stops.numerics.compiled import generic

STAGES = 12
SAFETY = 0.9
SMALLEST_FACTOR, LARGEST_FACTOR = 0.2, 10.0  # change of the step size after one step
SMALLEST_STEP = 1e-14  # share of the duration. The integration fails if it needs smaller steps


@generic
def integrate(rates, constants, state, duration, step, tolerance):
    """Move ``state`` over ``duration``, which is negative to go back in time. Changes ``state``.

    ``rates(state, constants, derivative)`` fills in the derivative. The error of each step stays
    below ``tolerance`` * (1 + abs(state)). ``step`` is the size of the first step to try.

    Returns whether the integration succeeded, and a good first step to continue with.
    """
    if duration == 0:
        return True, step
    slopes = np.empty((STAGES, len(state)))
    new = np.empty(len(state))
    rates(state, constants, slopes[0])
    time, rejected = 0.0, False
    step = math.copysign(step, duration)
    while True:
        is_last = abs(step) >= abs(duration - time)
        if is_last:
            next_step, step = step, duration - time
        elif not abs(step) >= SMALLEST_STEP * abs(duration):  # also if it is not a number
            return False, step
        runge_kutta_step(rates, constants, state, step, slopes, new)
        error = _error(state, new, step, slopes, tolerance)
        if not error < 1:  # also if it is not a number
            step *= _step_factor(error)
            rejected = True
            continue

        state[:] = new
        if is_last:
            return True, abs(next_step)
        time += step
        rates(state, constants, slopes[0])
        factor = _step_factor(error)
        step *= min(1.0, factor) if rejected else factor
        rejected = False


@generic
def sample(rates, constants, state, duration, step, tolerance, samples):
    """Like ``integrate``, but with stops at equal time steps, where the states are stored.

    ``samples`` (count, variables) receives them, with the start and the end.
    """
    solved, count = True, len(samples)
    samples[0] = state
    for i in range(1, count):
        solved, step = integrate(rates, constants, state, duration / (count - 1), step, tolerance)
        if not solved:
            samples[i:] = np.nan
            break
        samples[i] = state
    return solved, step


@generic
def runge_kutta_step(rates, constants, state, step, slopes, new):
    """One step of any size. ``slopes[0]`` must hold the derivative at ``state``.

    Fills in the other slopes, and the state after the step in ``new``.
    """
    for stage in range(1, STAGES + 1):
        new[:] = state
        for i in range(stage):
            share = step * dop853.WEIGHTS[stage, i]
            if share != 0:
                for n in range(len(state)):
                    new[n] += share * slopes[i, n]
        if stage < STAGES:
            rates(new, constants, slopes[stage])


@generic
def _error(state, new, step, slopes, tolerance):
    """Estimated error of a step, 1 is the largest allowed."""
    fifth_order = third_order = 0.0
    for n in range(len(state)):
        allowed = tolerance * (1 + max(abs(state[n]), abs(new[n])))
        fifth = third = 0.0
        for i in range(STAGES):
            fifth += dop853.ERROR_5[i] * slopes[i, n]
            third += dop853.ERROR_3[i] * slopes[i, n]
        fifth_order += (fifth / allowed) ** 2
        third_order += (third / allowed) ** 2
    if fifth_order == 0 and third_order == 0:
        return 0.0
    return abs(step) * fifth_order / math.sqrt((fifth_order + 0.01 * third_order) * len(state))


@generic
def _step_factor(error):
    if error == 0:
        return LARGEST_FACTOR
    if not math.isfinite(error):
        return SMALLEST_FACTOR
    factor = SAFETY / math.sqrt(math.sqrt(math.sqrt(error)))  # the error grows with the 8th power of the step
    return min(LARGEST_FACTOR, max(SMALLEST_FACTOR, factor))
