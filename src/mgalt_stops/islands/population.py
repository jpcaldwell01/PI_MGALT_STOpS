"""Random starting members."""

from mgalt_stops.islands.random import random_float
from mgalt_stops.islands.repair import chain_departures, round_switches


def random_members(problem, rng, count):
    """Members inside the limits, with matching dates."""
    low, high = problem.space.limits
    members = random_float(rng, low, high, (count, len(low)))
    for member in members:
        round_switches(problem.space, member)
        chain_departures(problem.space.layout, member)
    return members
