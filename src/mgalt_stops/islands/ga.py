"""Genetic algorithm island."""

import numpy as np

from mgalt_stops.islands.best_legs import substitute_legs
from mgalt_stops.islands.dates import repair_dates
from mgalt_stops.islands.island import IslandResult, IslandRun
from mgalt_stops.islands.population import random_members
from mgalt_stops.islands.random import random_int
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
    return [repair_dates(problem, np.clip(child, low, high)) for child in children]


def crossover(options, rng, parent1, parent2):
    """Swap random pieces of the binary strings of both parents."""
    shift = max(0, -min(parent1.min(), parent2.min()))  # no negative numbers
    numbers = [[round(x * DIGITS) for x in parent + shift] for parent in (parent1, parent2)]
    widths = [max(1, a.bit_length(), b.bit_length()) for a, b in zip(*numbers, strict=True)]
    strings = ["".join(f"{x:0{w}b}" for x, w in zip(row, widths, strict=True)) for row in numbers]

    length = len(strings[0])
    cuts = list(range(1, length))
    if options.mating_method == "random_crossover" and options.cross_points < len(cuts):
        cuts = sorted(rng.choice(cuts, options.cross_points, replace=False))

    kids = [list(string) for string in strings]
    for start, end in zip([0, *cuts], [*cuts, length], strict=True):
        for kid, other in zip(kids, reversed(strings), strict=True):
            if rng.random() <= options.crossover_probability:
                kid[start:end] = other[start:end]

    ends = np.cumsum(widths)
    children = [
        [int("".join(kid[end - width : end]), 2) for end, width in zip(ends, widths, strict=True)] for kid in kids
    ]
    return [np.array(child) / DIGITS - shift for child in children]
