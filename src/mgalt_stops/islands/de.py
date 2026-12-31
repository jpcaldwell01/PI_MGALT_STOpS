"""Differential evolution island."""
import numpy as np

from mgalt_stops.islands.best_legs import departure_order, substitute_first_legs, substitute_last_leg
from mgalt_stops.islands.dates import repair_dates
from mgalt_stops.islands.island import IslandResult, IslandRun
from mgalt_stops.islands.population import random_members
from mgalt_stops.islands.pruning import prune_to_clusters
from mgalt_stops.islands.random import random_float, random_int
from mgalt_stops.islands.sharing import BestSolutions

PRUNING_MIGRATION = 1       # the round after which the limits are pruned


def run_de(run: IslandRun) -> IslandResult:
    problem, options = run.problem, run.problem.mission.de
    members = run.add_shared(random_members(problem, run.rng, options.population))
    best = BestSolutions(*members.shape)
    costs, leg_costs = run.evaluate(members)
    problem.best_legs.remember(members, leg_costs)
    dates = []
    for generation in range(options.generations):
        run.report_generation(generation + 1, options.generations, costs)
        best.update(costs, members)
        dates.append(members[:, problem.space.layout.dates])

        trials = trial_members(problem, run.rng, best.members, best.costs)
        trial_costs, leg_costs = run.evaluate(trials)
        members, costs = survivors(options, run.rng, np.vstack((best.members, trials)),
                                   np.concatenate((best.costs, trial_costs)))
        # Known issue: these are the leg costs of the trial members, not of the survivors.
        problem.best_legs.remember(members, leg_costs)
        run.record(costs, leg_costs)
    best.update(costs, members)
    if problem.mission.cluster_pruning and run.migration == PRUNING_MIGRATION:
        prune_to_clusters(problem, np.vstack(dates))
    return run.finish(best)


def trial_members(problem, rng, members, costs):
    """A trial for every member: some variables come from a base vector plus the scaled
    difference of two other members. Base vectors lie between a random member and the best."""
    count = len(members)
    bases = _base_indices(rng, count)
    best = members[np.argmin(costs)]
    base_vectors = members[bases] + rng.random((count, 1)) * (best - members[bases])
    return np.array([_trial(problem, rng, members, i, bases[i], base_vectors[i]) for i in range(count)])


def _base_indices(rng, count):
    """Random order of all members in which none is in its own place."""
    while True:
        available = list(range(count))
        bases = [available.pop(random_int(rng, 0, len(available) - 1)) for _ in range(count)]
        for _ in range(12):
            if all(base != i for i, base in enumerate(bases)):
                return bases
            for i in range(count):
                if bases[i] == i:
                    other = i - 1 if i > 1 else i + 1
                    bases[i], bases[other] = bases[other], bases[i]


def _trial(problem, rng, members, target, base, base_vector):
    options, (low, high) = problem.mission.de, problem.space.limits
    genes = len(low)
    first = _other_member(rng, len(members), (target, base))
    second = _other_member(rng, len(members), (target, base, first))
    scale = random_float(rng, *options.scale, genes)
    mutant = base_vector + scale * (members[first] - members[second])
    trial = np.where(rng.random(genes) <= options.crossover_probability, mutant, members[target])
    if problem.mission.best_leg_tracking:
        order = departure_order(mutant, problem.setup.legs)
        substitute_first_legs(problem.best_legs, rng, trial, order)
        substitute_last_leg(problem.best_legs, rng, trial, order)
    return repair_dates(problem, np.clip(trial, low, high))


def _other_member(rng, count, taken):
    choice = random_int(rng, 0, count - 1)
    while choice in taken:
        choice = random_int(rng, 0, count - 1)
    return choice


def survivors(options, rng, members, costs):
    """The half that loses the fewest fights against random opponents."""
    losses = np.zeros(len(members))
    for i in range(len(members)):
        opponents = [j for j in range(len(members)) if j != i]
        for _ in range(options.tournament_size):
            opponent = opponents.pop(random_int(rng, 0, len(opponents) - 1))
            losses[i] += costs[opponent] <= costs[i]
    order = np.argsort(losses)[: len(members) // 2]
    return members[order], costs[order]
