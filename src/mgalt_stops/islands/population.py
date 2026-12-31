"""Random starting members."""

from mgalt_stops.islands.dates import chain_departures
from mgalt_stops.islands.random import random_float


def random_members(problem, rng, count):
    """Members inside the limits, with matching dates."""
    low, high = problem.space.limits
    members = random_float(rng, low, high, (count, len(low)))
    for member in members:
        chain_departures(problem.space.layout, member)
    return members
