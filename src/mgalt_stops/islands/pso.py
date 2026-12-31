"""Particle swarm island."""

import numpy as np

from mgalt_stops.islands.best_legs import departure_order, substitute_first_legs, substitute_last_leg
from mgalt_stops.islands.dates import chain_departures, repair_dates
from mgalt_stops.islands.island import IslandResult, IslandRun
from mgalt_stops.islands.random import random_int
from mgalt_stops.islands.sharing import BestSolutions
from mgalt_stops.solvers.setup import DIRECT

NO_COST = 999999999999999


class Swarm:
    """Positions and velocities (bees, genes), and what each bee knows."""

    def __init__(self, problem, rng):
        low, high = problem.space.limits
        count, genes = problem.mission.pso.population, len(low)
        fastest = problem.mission.pso.max_velocity * (high - low)
        numbers = rng.random((count, genes, 2))
        self.positions = low + (high - low) * numbers[:, :, 0]
        self.velocities = -fastest + (fastest - -fastest) * numbers[:, :, 1]
        self.costs = np.zeros(count)
        self.own_best, self.own_best_costs = np.zeros((count, genes)), np.full(count, NO_COST, dtype=float)
        self.known_best, self.known_best_costs = np.zeros((count, genes)), np.full(count, NO_COST, dtype=float)
        for position in self.positions:
            _set_first_departures(problem, position)


def _set_first_departures(problem, position):
    """Known issue: with the direct solver, legs between two flybys get their arrival date as departure."""
    layout = problem.space.layout
    if problem.mission.solver != DIRECT:
        chain_departures(layout, position)
    elif layout.legs > 1:
        position[layout.departure(1)] = position[0] + position[layout.time_of_flight(0)]
        for leg in range(1, layout.legs - 1):
            position[layout.departure(leg)] += position[layout.time_of_flight(leg)]


def starting_members(problem, swarm):
    """The positions. Known issue: with one leg and the direct solver, the lower limits instead."""
    if problem.mission.solver == DIRECT and problem.setup.legs == 1:
        return np.tile(problem.space.limits[0], (len(swarm.positions), 1))
    return swarm.positions.copy()


def run_pso(run: IslandRun) -> IslandResult:
    problem, options = run.problem, run.problem.mission.pso
    swarm = Swarm(problem, run.rng)
    members = starting_members(problem, swarm)
    if run.migration > 0:
        members = run.add_shared(members)
        swarm.positions = members.copy()
    best = BestSolutions(*members.shape)
    for step in range(options.steps):
        costs, leg_costs = run.evaluate(swarm.positions)
        swarm.costs = costs
        run.record(costs, leg_costs)
        problem.best_legs.remember(members, leg_costs)
        for bee in np.flatnonzero(costs < swarm.own_best_costs):
            swarm.own_best[bee] = swarm.positions[bee]
            swarm.own_best_costs[bee] = int(costs[bee])  # known issue: loses the decimals
        run.report_generation(step + 1, options.steps, costs)
        best.update(costs, members)
        move(problem, run.rng, swarm)
        members = swarm.positions.copy()
    return run.finish(best)


def move(problem, rng, swarm):
    """Pull every bee towards its own best position and the best its informants know."""
    options, (low, high) = problem.mission.pso, problem.space.limits
    fastest = options.max_velocity * (high - low)
    pull = options.others_confidence
    order = departure_order(swarm.positions[0], problem.setup.legs)
    for bee in range(len(swarm.positions)):
        informants = _informants(rng, bee, len(swarm.positions), options.informants)
        informant = informants[np.argmin(swarm.costs[informants])]
        if swarm.costs[informant] < swarm.known_best_costs[bee]:
            swarm.known_best[bee] = swarm.positions[informant]
            swarm.known_best_costs[bee] = swarm.costs[informant]

        position = swarm.positions[bee]
        velocity = (
            options.own_confidence * swarm.velocities[bee]
            + rng.random() * pull * (swarm.own_best[bee] - position)
            + rng.random() * pull * (swarm.known_best[bee] - position)
        )
        position = position + velocity
        if problem.mission.best_leg_tracking:
            substitute_first_legs(problem.best_legs, rng, position, order)
            substitute_last_leg(problem.best_legs, rng, position, order)

        velocity = np.clip(velocity, -fastest, fastest)
        outside = (position < low) | (position > high)
        swarm.velocities[bee] = np.where(outside, -velocity, velocity)
        swarm.positions[bee] = repair_dates(problem, np.clip(position, low, high))


def _informants(rng, bee, count, wanted):
    """Random other bees. Known issue: they are not all different, and bee 0 and most often bee 1
    are left out, because the check for repeated choices compares with True."""
    informants = []
    for i in range(wanted):
        excluded = {0, bee} if i == 1 or wanted == 1 else {0, bee, 1}
        choice = 0
        while choice in excluded:
            choice = random_int(rng, 0, count - 1)
        informants.append(choice)
    return informants
