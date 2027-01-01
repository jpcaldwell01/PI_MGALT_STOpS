"""Differential evolution island.

Every member gets a trial: another member, moved by the scaled difference of two more. While the members are far apart
these differences are large, and as they gather the steps become smaller by themselves. The better of all members and
trials go on.

Section 3.2 of the thesis, after K. V. Price, R. M. Storn and J. A. Lampinen, Differential Evolution: A Practical
Approach to Global Optimization.
"""

import numpy as np

from mgalt_stops.islands.best_legs import substitute_legs
from mgalt_stops.islands.island import IslandResult, IslandRun
from mgalt_stops.islands.population import random_members
from mgalt_stops.islands.pruning import prune_to_clusters
from mgalt_stops.islands.random import random_float, random_int, roulette
from mgalt_stops.islands.repair import repair_member
from mgalt_stops.islands.sharing import BestSolutions

PRUNING_MIGRATION = 1  # the round after which the limits are pruned


def run_de(run: IslandRun) -> IslandResult:
    """One turn of the island. After its turn in the second round it also does the cluster pruning, if the mission asks
    for it."""
    problem, options = run.problem, run.problem.mission.de
    members = run.add_shared(random_members(problem, run.rng, options.population))
    best = BestSolutions(*members.shape, problem.setup.legs)
    costs, leg_costs = run.evaluate(members)
    problem.best_legs.remember(members, leg_costs)
    dates = []
    for generation in range(options.generations):
        run.report_generation(generation + 1, options.generations, costs)
        best.update(costs, members, leg_costs)
        dates.append(members[:, problem.space.layout.dates])

        trials = trial_members(problem, run.rng, best.members, best.costs)
        trial_costs, trial_leg_costs = run.evaluate(trials)
        members, costs, leg_costs = survivors(
            options,
            run.rng,
            np.vstack((best.members, trials)),
            np.concatenate((best.costs, trial_costs)),
            np.vstack((best.leg_costs, trial_leg_costs)),
        )
        problem.best_legs.remember(members, leg_costs)
        run.record(costs, leg_costs)
    best.update(costs, members, leg_costs)
    if problem.mission.cluster_pruning and run.migration == PRUNING_MIGRATION:
        prune_to_clusters(problem, np.vstack(dates))
    return run.finish(best)


def trial_members(problem, rng, members, costs):
    """A trial for every member: some variables come from a base vector plus the scaled
    difference of two other members."""
    count, method = len(members), problem.mission.de.base_method
    best = np.argmin(costs)
    bases = np.full(count, best) if method == "best_so_far" else _base_indices(rng, count)
    base_vectors = members[bases]
    if method == "random_best_blend":
        base_vectors = members[bases] + rng.random((count, 1)) * (members[best] - members[bases])
    return np.array([_trial(problem, rng, members, i, bases[i], base_vectors[i]) for i in range(count)])


def _base_indices(rng, count):
    """Random order of all members in which none is in its own place."""
    while True:
        bases = rng.permutation(count)
        if np.all(bases != np.arange(count)):
            return bases


def _trial(problem, rng, members, target, base, base_vector):
    """A mutant, Eq. 3.1 of the thesis, mixed with the member ``target`` variable by variable."""
    options, genes = problem.mission.de, members.shape[1]
    first = _other_member(rng, len(members), (target, base))
    second = _other_member(rng, len(members), (target, base, first))
    scale = options.scale
    if options.scale_method != "constant":
        scale = random_float(rng, *options.scale, genes if options.scale_method == "jitter" else None)
    mutant = base_vector + scale * (members[first] - members[second])
    trial = np.where(rng.random(genes) <= options.crossover_probability, mutant, members[target])
    if problem.mission.best_leg_tracking:
        substitute_legs(problem.best_legs, rng, trial, problem.space.layout)
    return repair_member(problem, trial)


def _other_member(rng, count, taken):
    """Index of a random member that is not in ``taken``."""
    choice = random_int(rng, 0, count - 1)
    while choice in taken:
        choice = random_int(rng, 0, count - 1)
    return choice


def survivors(options, rng, members, costs, leg_costs):
    """The half that goes on: members, costs and leg costs."""
    order = _order_of_survival(options, rng, costs)[: len(members) // 2]
    return members[order], costs[order], leg_costs[order]


def _order_of_survival(options, rng, costs):
    """Indices of the members, those that go on first."""
    if options.survival_method == "natural_selection":
        return np.argsort(costs)
    if options.survival_method == "weighted_random":
        return roulette(rng, costs, len(costs) // 2, options.weight)
    # Those that lose the fewest fights against random opponents
    losses = np.zeros(len(costs))
    for i in range(len(costs)):
        opponents = [j for j in range(len(costs)) if j != i]
        for _ in range(options.tournament_size):
            opponent = opponents.pop(random_int(rng, 0, len(opponents) - 1))
            losses[i] += costs[opponent] <= costs[i]
    return np.argsort(losses)
