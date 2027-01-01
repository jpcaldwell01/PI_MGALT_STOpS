"""Particle swarm island.

The members fly through the search space like bees that look for nectar. Each one is pulled to the best place it has
found itself, and to the best one that some others, its informants, have told it about.

Section 3.3 of the thesis, after M. Clerc, Particle Swarm Optimization.
"""

import numpy as np

from mgalt_stops.islands.best_legs import substitute_legs
from mgalt_stops.islands.island import IslandResult, IslandRun
from mgalt_stops.islands.repair import chain_departures, repair_member, round_switches
from mgalt_stops.islands.sharing import BestSolutions


class Swarm:
    """Positions and velocities (bees, genes), and what each bee knows."""

    def __init__(self, problem, rng):
        low, high = problem.space.limits
        count, genes = problem.mission.pso.population, len(low)
        fastest = problem.mission.pso.max_velocity * (high - low)
        numbers = rng.random((count, genes, 2))
        self.positions = low + (high - low) * numbers[:, :, 0]
        self.velocities = -fastest + (fastest - -fastest) * numbers[:, :, 1]
        self.own_best, self.own_best_costs = np.zeros((count, genes)), np.full(count, np.inf)
        self.known_best, self.known_best_costs = np.zeros((count, genes)), np.full(count, np.inf)
        for position in self.positions:
            round_switches(problem.space, position)
            chain_departures(problem.space.layout, position)

    def remember(self, costs):
        """Let each bee remember its best position."""
        better = costs < self.own_best_costs
        self.own_best[better], self.own_best_costs[better] = self.positions[better], costs[better]


def run_pso(run: IslandRun) -> IslandResult:
    """One turn of the island. It always begins with a new swarm."""
    problem, options = run.problem, run.problem.mission.pso
    swarm = Swarm(problem, run.rng)
    swarm.positions = run.add_shared(swarm.positions)
    best = BestSolutions(*swarm.positions.shape, problem.setup.legs)
    for step in range(options.steps):
        costs, leg_costs = run.evaluate(swarm.positions)
        swarm.remember(costs)
        run.record(costs, leg_costs)
        problem.best_legs.remember(swarm.positions, leg_costs)
        run.report_generation(step + 1, options.steps, costs)
        best.update(costs, swarm.positions, leg_costs)
        move(problem, run.rng, swarm, own_confidence(options, step))
    return run.finish(best)


def own_confidence(options, step):
    """Share of its velocity that a bee keeps in the move after a step, counted from 0.

    Falls in a straight line from ``own_confidence`` to ``final_own_confidence``, which it reaches in the last move
    that leads to an evaluation. Each round starts with a new swarm, so it starts at the top again.
    """
    if options.final_own_confidence is None or options.final_own_confidence >= options.own_confidence:
        return options.own_confidence
    share = min(1, step / max(1, options.steps - 2))
    return options.own_confidence + share * (options.final_own_confidence - options.own_confidence)


def move(problem, rng, swarm, confidence):
    """Pull every bee towards its own best position and the best one of its informants.

    ``confidence`` is the share of its velocity that it keeps.
    """
    options, (low, high) = problem.mission.pso, problem.space.limits
    fastest = options.max_velocity * (high - low)
    pull = options.others_confidence
    for bee in range(len(swarm.positions)):
        informants = _informants(rng, bee, len(swarm.positions), options.informants)
        informant = informants[np.argmin(swarm.own_best_costs[informants])]
        if swarm.own_best_costs[informant] < swarm.known_best_costs[bee]:
            swarm.known_best[bee] = swarm.own_best[informant]
            swarm.known_best_costs[bee] = swarm.own_best_costs[informant]

        position = swarm.positions[bee]
        velocity = (
            confidence * swarm.velocities[bee]
            + rng.random() * pull * (swarm.own_best[bee] - position)
            + rng.random() * pull * (swarm.known_best[bee] - position)
        )
        position = position + velocity
        if problem.mission.best_leg_tracking:
            substitute_legs(problem.best_legs, rng, position, problem.space.layout)

        velocity = np.clip(velocity, -fastest, fastest)
        outside = (position < low) | (position > high)
        swarm.velocities[bee] = np.where(outside, -velocity, velocity)
        swarm.positions[bee] = repair_member(problem, position)


def _informants(rng, bee, count, wanted):
    """Different other bees, all equally likely."""
    others = np.delete(np.arange(count), bee)
    return rng.choice(others, min(wanted, len(others)), replace=False)
