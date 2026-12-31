"""Direct solver: thrust and thrust angle are constant in each segment of a leg."""

import math

import numpy as np

from mgalt_stops.numerics.compiled import compiled
from mgalt_stops.numerics.integrator import integrate, no_exit, sample
from mgalt_stops.solvers.eom import direct_rates
from mgalt_stops.solvers.setup import MU, TU, force
from mgalt_stops.solvers.shooting import shoot_all

TOLERANCE = 1e-11  # of the integration, relative and absolute
FIRST_STEP = 0.1  # [TU]


@compiled
def engine(setup, thrust_gene):
    """Thrust [kg DU/TU^2] and mass flow [kg/TU] of a segment."""
    if setup.variable_thrust:
        newton = thrust_gene
    else:
        newton = 0.0 if thrust_gene == 0 else setup.thrust
    return force(newton), 0.0 if newton == 0 else setup.mass_flow * TU


@compiled
def _segment(setup, member, leg, is_forward, i):
    """Constants of the motion in segment ``i`` of an arc, in the order of integration."""
    segment = i if is_forward else setup.segments - 1 - i
    gene = setup.genes.steering[leg] + 2 * segment
    thrust, mass_flow = engine(setup, member[gene])
    angle = math.radians(member[gene + 1])
    return MU, thrust, math.sin(angle), math.cos(angle), mass_flow


@compiled
def _advance(constants, state, duration, step):
    solved, _, step = integrate(direct_rates, no_exit, constants, state, duration, step, TOLERANCE)
    return solved, step


@compiled
def fly_direct(setup, member, leg, is_forward, start, duration):
    """See ``shooting``."""
    state, half, step = start.copy(), setup.segments // 2, FIRST_STEP
    for i in range(half):
        constants = _segment(setup, member, leg, is_forward, i)
        solved, step = _advance(constants, state, duration / half, step)
        if not solved:
            return False, state
    return True, state


@compiled
def sample_direct(setup, member, leg, is_forward, start, duration, samples):
    """The same arc for plots. ``samples`` (segments, count, 5) receives states at equal time steps."""
    state, half = start.copy(), setup.segments // 2
    for i in range(half):
        constants = _segment(setup, member, leg, is_forward, i)
        sample(_advance, constants, state, duration / half, FIRST_STEP, samples[i])


@compiled
def direct_masses(setup, member, leg, start_mass, match_mass, half_time):
    """The segments that thrust in the second half burn the rest."""
    first, half = setup.genes.steering[leg], setup.segments // 2
    thrust_genes = member[first : first + 2 * setup.segments : 2]
    arrival_mass = match_mass
    for gene in thrust_genes[half:]:
        arrival_mass -= engine(setup, gene)[1] * half_time / half
    if not np.isnan(setup.duty_cycle):
        duty_cycle = setup.duty_cycle
    else:
        duty_cycle = 1.0 if setup.variable_thrust else np.mean(thrust_genes)
    return arrival_mass, arrival_mass, duty_cycle


@compiled
def solve_direct(setup, members, states, leg_costs, solved):
    """See ``shooting.shoot_all``."""
    shoot_all(fly_direct, direct_masses, setup, members, states, leg_costs, solved)
