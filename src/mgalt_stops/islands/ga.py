"""Genetic algorithm island."""

import numpy as np

from mgalt_stops.islands.best_legs import departure_order, substitute_first_legs, substitute_last_leg
from mgalt_stops.islands.dates import repair_dates
from mgalt_stops.islands.island import IslandResult, IslandRun
from mgalt_stops.islands.population import random_members
from mgalt_stops.islands.random import random_int
from mgalt_stops.islands.sharing import BestSolutions

DIGITS = 1000  # variables are mated as binary numbers with 3 decimals


def run_ga(run: IslandRun) -> IslandResult:
    problem, options = run.problem, run.problem.mission.ga
    members = run.add_shared(random_members(problem, run.rng, options.population))
    best = BestSolutions(*members.shape)
    for generation in range(options.generations):
        costs, leg_costs = run.evaluate(members)
        run.record(costs, leg_costs)
        problem.best_legs.remember(members, leg_costs)
        run.report_generation(generation + 1, options.generations, costs)
        best.update(costs, members)
        members = next_generation(problem, run.rng, members, costs)
    return run.finish(best)


def next_generation(problem, rng, members, costs):
    """The elite, and children of random pairs of tournament winners.

    Known issue: the best member is never a parent.
    """
    options = problem.mission.ga
    parents = tournament(options, rng, members[np.argsort(costs)])
    new = np.zeros_like(members)
    new[: options.elite] = parents[: options.elite]
    for i in range(options.elite, len(members), 2):
        first = parents[_skipping_first(rng, len(parents))]
        second = parents[_skipping_first(rng, len(parents))]
        children = mate(problem, rng, first, second)
        new[i : i + 2] = children[: len(members) - i]
    return new


def tournament(options, rng, ranked):
    """The elite, then the winner of each tournament until everyone has fought.

    ``ranked`` are the members, best first. Known issue: with an elite of 2 or more, the wrong
    members are kept out of the tournaments.
    """
    winners = list(range(options.elite))
    available = list(range(len(ranked)))
    for i in range(options.elite):
        del available[i]
    while len(available) > 1:
        fighters = [
            available.pop(_skipping_first(rng, len(available)))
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
        order = departure_order(children[0], problem.setup.legs)
        for child in children:
            substitute_first_legs(problem.best_legs, rng, child, order)
        for child in children:
            substitute_last_leg(problem.best_legs, rng, child, order)
    return [repair_dates(problem, np.clip(child, low, high)) for child in children]


def crossover(options, rng, parent1, parent2):
    """Swap random pieces of the binary strings of both parents."""
    shift = max(0, -min(parent1.min(), parent2.min()))  # no negative numbers
    numbers = [[int(x * DIGITS) for x in parent + shift] for parent in (parent1, parent2)]
    widths = [max(1, a.bit_length(), b.bit_length()) for a, b in zip(*numbers, strict=True)]
    strings = ["".join(f"{x:0{w}b}" for x, w in zip(row, widths, strict=True)) for row in numbers]

    places = list(range(len(strings[0]) - 1))
    count = len(places) if options.mating_method == "uniform_crossover" else min(options.cross_points, len(places))
    # Known issue: the piece behind the last cut is never swapped.
    cuts = sorted([0] + [places.pop(_skipping_first(rng, len(places))) for _ in range(count)])

    kids = [list(string) for string in strings]
    for start, end in zip(cuts, cuts[1:], strict=False):
        for kid, other in zip(kids, reversed(strings), strict=True):
            if rng.random() <= options.crossover_probability:
                kid[start:end] = other[start:end]

    ends = np.cumsum(widths)
    children = [
        [int("".join(kid[end - width : end]), 2) for end, width in zip(ends, widths, strict=True)] for kid in kids
    ]
    return [np.array(child) / DIGITS - shift for child in children]


def _skipping_first(rng, count):
    """Random index that is only 0 if there is no other. Known issue: 0 should be as likely as the rest."""
    return random_int(rng, 1, count - 1)
