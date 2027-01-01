"""Indirect solvers: three costates per arc steer a constant thrust.

The Indirect Method, section 2.1.2 of the thesis, after Conway, Spacecraft Trajectory Optimization (2010). The costates
at the start of an arc are its only steering variables. Equations of motion change them along the way, and they give
the direction of the thrust at every moment. That makes a small search space: 6 steering variables for a leg with two
arcs.

The engine never stops, so these solvers have no coast arcs. What a trajectory burns depends on its flight time alone,
or with solar power also on its distances from the Sun. So with the goal 'propellant' they find shorter flights, not
better use of the engine. The direct solvers can switch it off.
"""

import numpy as np

from mgalt_stops.numerics.compiled import compiled
from mgalt_stops.numerics.integrator import integrate, no_exit, sample
from mgalt_stops.solvers.costate_limits import find_limit
from mgalt_stops.solvers.engine import solar_parts
from mgalt_stops.solvers.eom import (
    costate_side,
    free_costate_rates,
    indirect_rates,
    solar_free_costate_rates,
    solar_indirect_rates,
)
from mgalt_stops.solvers.forward import shoot_forward
from mgalt_stops.solvers.setup import MU, TU, force
from mgalt_stops.solvers.shooting import evaluate_rows, shoot

TOLERANCE = 1e-11  # of the integration, relative and absolute
FIRST_STEP = 0.1  # [TU]


@compiled
def _start(setup, member, leg, is_forward, start):
    """State at the start of an arc, with the costates of its genes, and the constants of its motion."""
    first = setup.genes.steering[leg] if is_forward else setup.genes.steering[leg] + 3
    state = np.empty(8)
    state[:3] = member[first : first + 3]
    state[3:] = start
    return state, (MU, force(setup.thrust), setup.mass_flow * TU, solar_parts(setup))


@compiled
def _advance(constants, state, duration, step):
    """Integrate in pieces that end where a costate reaches its limit, so that each piece is smooth."""
    mu, thrust, mass_flow, solar = constants
    solved, rest = True, duration
    while solved and rest != 0:
        sides = costate_side(state[0]), costate_side(state[1]), costate_side(state[2])
        if solar != 0:
            varying = mu, thrust, mass_flow, sides, solar
            solved, rest, step = integrate(solar_indirect_rates, find_limit, varying, state, rest, step, TOLERANCE)
        else:
            plain = mu, thrust, mass_flow, sides
            solved, rest, step = integrate(indirect_rates, find_limit, plain, state, rest, step, TOLERANCE)
    return solved, step


@compiled
def fly_indirect(setup, member, leg, is_forward, start, duration):
    """Fly an arc with costates that count as -1 or 1 beyond these limits, see ``shooting``."""
    state, constants = _start(setup, member, leg, is_forward, start)
    solved, _ = _advance(constants, state, duration, FIRST_STEP)
    return solved, state[3:]


@compiled
def sample_indirect(setup, member, leg, is_forward, start, duration, samples):
    """The same arc for plots. ``samples`` (count, 8) receives costates and states at equal time steps."""
    state, constants = _start(setup, member, leg, is_forward, start)
    sample(_advance, constants, state, duration, FIRST_STEP, samples)


@compiled
def _advance_free(constants, state, duration, step):
    """Integrate with costates of any size."""
    mu, thrust, mass_flow, solar = constants
    if solar != 0:
        solved, _, step = integrate(solar_free_costate_rates, no_exit, constants, state, duration, step, TOLERANCE)
    else:
        plain = mu, thrust, mass_flow
        solved, _, step = integrate(free_costate_rates, no_exit, plain, state, duration, step, TOLERANCE)
    return solved, step


@compiled
def fly_free(setup, member, start, duration):
    """Fly the whole leg with costates of any size, see ``forward``."""
    state, constants = _start(setup, member, 0, True, start)
    solved, _ = _advance_free(constants, state, duration, FIRST_STEP)
    return solved, state[3:]


@compiled
def sample_free(setup, member, leg, is_forward, start, duration, samples):
    """The same arc for plots, see ``sample_indirect``."""
    state, constants = _start(setup, member, leg, is_forward, start)
    sample(_advance_free, constants, state, duration, FIRST_STEP, samples)


@compiled
def indirect_masses(setup, member, leg, start_mass, match_mass, half_time, excess):
    """Arrival mass [kg] and duty cycle, see ``shooting``.

    The engine never stops, so both halves of a leg burn the same.
    """
    duty_cycle = 1.0 if np.isnan(setup.duty_cycle) else setup.duty_cycle
    return start_mass - 2 * (start_mass - match_mass) - excess, duty_cycle


@compiled
def _shoot(setup, member, states, leg_costs):
    """``shooting.shoot`` with the functions of this solver."""
    return shoot(fly_indirect, indirect_masses, setup, member, states, leg_costs)


@compiled
def solve_indirect(setup, members, states, leg_costs, solved):
    """Evaluate members of the solver INDIRECT, see ``shooting.evaluate_rows``."""
    evaluate_rows(_shoot, setup, members, states, leg_costs, solved)


@compiled
def _shoot_forward(setup, member, states, leg_costs):
    """``forward.shoot_forward`` with the functions of this solver."""
    return shoot_forward(fly_free, setup, member, states, leg_costs)


@compiled
def solve_lt_indirect(setup, members, states, leg_costs, solved):
    """Evaluate members of the solver LT_INDIRECT, a single leg from start to end. See ``shooting.evaluate_rows``."""
    evaluate_rows(_shoot_forward, setup, members, states, leg_costs, solved)
