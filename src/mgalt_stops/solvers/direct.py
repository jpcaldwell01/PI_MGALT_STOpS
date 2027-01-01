"""Direct solver: thrust and thrust angle are constant in each segment of a leg.

The Direct Method, section 2.1.1 of the thesis. With N segments a leg has 2 N steering variables, Eq. 2.1, and with
that a large search space. But the engine can be throttled or stop, so it can save propellant.
"""

import math

import numpy as np

from mgalt_stops.numerics.compiled import compiled
from mgalt_stops.numerics.integrator import integrate, no_exit, sample
from mgalt_stops.solvers.engine import solar_parts
from mgalt_stops.solvers.eom import direct_rates, solar_direct_rates
from mgalt_stops.solvers.forward import shoot_forward
from mgalt_stops.solvers.setup import MU, TU, force
from mgalt_stops.solvers.shooting import evaluate_rows, shoot

TOLERANCE = 1e-11  # of the integration, relative and absolute
FIRST_STEP = 0.1  # [TU]


@compiled
def engine(setup, thrust_gene):
    """Thrust [kg DU/TU^2] and mass flow [kg/TU] of a segment, at 1 DU if they depend on solar power."""
    if setup.variable_thrust:
        newton = thrust_gene
    else:
        newton = 0.0 if thrust_gene == 0 else setup.thrust
    if setup.flow_follows_thrust:
        return force(newton), setup.mass_flow * TU * (newton / setup.thrust)
    return force(newton), 0.0 if newton == 0 else setup.mass_flow * TU


@compiled
def _segment(setup, member, leg, is_forward, i):
    """Constants of the motion in segment ``i`` of an arc, in the order of integration, for ``_advance``."""
    segment = i if is_forward else setup.segments - 1 - i
    gene = setup.genes.steering[leg] + 2 * segment
    thrust, mass_flow = engine(setup, member[gene])
    angle = math.radians(member[gene + 1])
    return MU, thrust, math.sin(angle), math.cos(angle), mass_flow, solar_parts(setup)


@compiled
def _advance(constants, state, duration, step):
    """Move ``state`` through a segment. Returns whether that succeeded, and a good first step to continue with."""
    mu, thrust, sin_phi, cos_phi, mass_flow, solar = constants
    if solar != 0:
        solved, _, step = integrate(solar_direct_rates, no_exit, constants, state, duration, step, TOLERANCE)
    else:
        plain = mu, thrust, sin_phi, cos_phi, mass_flow
        solved, _, step = integrate(direct_rates, no_exit, plain, state, duration, step, TOLERANCE)
    return solved, step


@compiled
def _fly_segments(setup, member, leg, is_forward, start, duration, count):
    """Fly the first ``count`` segments of an arc. Returns whether that succeeded and the state at the end."""
    state, step = start.copy(), FIRST_STEP
    for i in range(count):
        constants = _segment(setup, member, leg, is_forward, i)
        solved, step = _advance(constants, state, duration / count, step)
        if not solved:
            return False, state
    return True, state


@compiled
def fly_half(setup, member, leg, is_forward, start, duration):
    """Half of the segments, see ``shooting``."""
    return _fly_segments(setup, member, leg, is_forward, start, duration, setup.segments // 2)


@compiled
def fly_all(setup, member, start, duration):
    """All segments, see ``forward``."""
    return _fly_segments(setup, member, 0, True, start, duration, setup.segments)


@compiled
def sample_direct(setup, member, leg, is_forward, start, duration, samples):
    """The same arc for plots. ``samples`` (segments, count, 5) receives states at equal time steps."""
    state = start.copy()
    for i in range(len(samples)):
        constants = _segment(setup, member, leg, is_forward, i)
        sample(_advance, constants, state, duration / len(samples), FIRST_STEP, samples[i])


@compiled
def direct_masses(setup, member, leg, start_mass, match_mass, half_time, excess):
    """Arrival mass [kg] and duty cycle, see ``shooting``.

    The segments that thrust in the second half burn the rest. The duty cycle is the share of the segments that thrust,
    if the engine is on or off. For variable thrust it is 1, as in the original.
    """
    first, half = setup.genes.steering[leg], setup.segments // 2
    thrust_genes = member[first : first + 2 * setup.segments : 2]
    arrival_mass = match_mass
    for gene in thrust_genes[half:]:
        arrival_mass -= engine(setup, gene)[1] * half_time / half
    arrival_mass -= excess
    if not np.isnan(setup.duty_cycle):
        duty_cycle = setup.duty_cycle
    else:
        duty_cycle = 1.0 if setup.variable_thrust else np.mean(thrust_genes)
    return arrival_mass, duty_cycle


@compiled
def _shoot(setup, member, states, leg_costs):
    """``shooting.shoot`` with the functions of this solver."""
    return shoot(fly_half, direct_masses, setup, member, states, leg_costs)


@compiled
def solve_direct(setup, members, states, leg_costs, solved):
    """Evaluate members of the solver DIRECT, see ``shooting.evaluate_rows``."""
    evaluate_rows(_shoot, setup, members, states, leg_costs, solved)


@compiled
def _shoot_forward(setup, member, states, leg_costs):
    """``forward.shoot_forward`` with the functions of this solver."""
    return shoot_forward(fly_all, setup, member, states, leg_costs)


@compiled
def solve_lt_direct(setup, members, states, leg_costs, solved):
    """Evaluate members of the solver LT_DIRECT, a single leg from start to end. See ``shooting.evaluate_rows``."""
    evaluate_rows(_shoot_forward, setup, members, states, leg_costs, solved)
