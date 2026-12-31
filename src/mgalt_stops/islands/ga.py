"""Genetic algorithm island."""

import numpy as np

from mgalt_stops.islands.best_legs import substitute_legs
from mgalt_stops.islands.island import IslandResult, IslandRun
from mgalt_stops.islands.population import random_members
from mgalt_stops.islands.random import random_int
from mgalt_stops.islands.repair import repair_member
from mgalt_stops.islands.sharing import BestSolutions

DIGITS = 1000  # variables are mated as binary numbers with 3 decimals


def run_ga(run: IslandRun) -> IslandResult:
    problem, options = run.problem, run.problem.mission.ga
    members = run.add_shared(random_members(problem, run.rng, options.population))
    best = BestSolutions(*members.shape, problem.setup.legs)
    for generation in range(options.generations):
        costs, leg_costs = run.evaluate(members)
        run.record(costs, leg_costs)
        problem.best_legs.remember(members, leg_costs)
        run.report_generation(generation + 1, options.generations, costs)
        best.update(costs, members, leg_costs)
        members = next_generation(problem, run.rng, members, costs)
    return run.finish(best)


def next_generation(problem, rng, members, costs):
    """The elite, and children of random pairs out of the elite and the tournament winners."""
    options = problem.mission.ga
    parents = tournament(options, rng, members[np.argsort(costs)])
    new = np.zeros_like(members)
    new[: options.elite] = parents[: options.elite]
    for i in range(options.elite, len(members), 2):
        first = parents[random_int(rng, 0, len(parents) - 1)]
        second = parents[random_int(rng, 0, len(parents) - 1)]
        children = mate(problem, rng, first, second)
        new[i : i + 2] = children[: len(members) - i]
    return new


def tournament(options, rng, ranked):
    """The elite, then the winner of each tournament until everyone else has fought.

    ``ranked`` are the members, best first.
    """
    winners = list(range(options.elite))
    available = list(range(options.elite, len(ranked)))
    while len(available) > 1:
        fighters = [
            available.pop(random_int(rng, 0, len(available) - 1))
            for _ in range(min(options.tournament_size, len(available)))
        ]
        winners.append(min(fighters))
    return ranked[winners]


def mate(problem, rng, parent1, parent2):
    """Two children: crossover of the parents' bits, mutation, and reuse of remembered legs."""
    options = problem.mission.ga
    children = crossover(options, rng, parent1, parent2)
    low, high = problem.space.limits
    for i in range(2):
        if rng.random() <= options.mutation_probability:
            children[i] = (high - low) * rng.random(len(low)) + low

    if problem.mission.best_leg_tracking:
        for child in children:
            substitute_legs(problem.best_legs, rng, child, problem.space.layout)
    return [repair_member(problem, child) for child in children]


def crossover(options, rng, parent1, parent2):
    """Swap random pieces of the binary strings of both parents.

    The string of a parent holds all its variables, one after the other. Both parents use as many
    bits for a variable as the larger value needs.
    """
    shift = max(0, -min(parent1.min(), parent2.min()))  # no negative numbers
    numbers = np.rint((np.array([parent1, parent2]) + shift) * DIGITS).astype(np.int64)
    widths = np.maximum(1, np.frexp(numbers.max(axis=0))[1])  # bits of each variable
    length = np.sum(widths)

    cuts = np.arange(1, length)
    if options.mating_method == "random_crossover" and options.cross_points < len(cuts):
        cuts = np.sort(rng.choice(cuts, options.cross_points, replace=False))
    edges = np.concatenate(([0], cuts, [length]))
    swaps = rng.random((len(edges) - 1, 2)) <= options.crossover_probability  # of each piece, for both children

    ends = np.cumsum(widths)
    places = np.repeat(ends, widths) - 1 - np.arange(length)  # of each bit in its variable, 0 is the last
    children = []
    for child in range(2):
        bits = np.repeat(swaps[:, child], np.diff(edges)).astype(np.int64) << places
        swapped = np.add.reduceat(bits, ends - widths)  # bits of each variable that come from the other parent
        children.append((numbers[child] & ~swapped) | (numbers[1 - child] & swapped))
    return [child / DIGITS - shift for child in children]
