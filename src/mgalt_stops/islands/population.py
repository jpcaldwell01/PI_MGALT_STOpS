"""Random starting members."""

from mgalt_stops.islands.best_legs import substitute_legs
from mgalt_stops.islands.random import random_float
from mgalt_stops.islands.repair import chain_departures, repair_member, round_switches


def random_members(problem, rng, count):
    """Members inside the limits, with matching dates."""
    low, high = problem.space.limits
    members = random_float(rng, low, high, (count, len(low)))
    for member in members:
        round_switches(problem.space, member)
        chain_departures(problem.space.layout, member)
    return members


def members_with_best_legs(problem, rng, count):
    """Random members, some with remembered legs."""
    members = random_members(problem, rng, count)
    if problem.mission.best_leg_tracking:
        for member in members:
            substitute_legs(problem.best_legs, rng, member, problem.space.layout)
            member[:] = repair_member(problem, member)
    return members
