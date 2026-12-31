"""Cost of a trajectory: how far the forward and backward arcs miss each other."""

import numpy as np

from mgalt_stops.numerics.compiled import compiled
from mgalt_stops.solvers.setup import TU


@compiled
def match_cost(setup, leg, forward, backward, flight_time):
    """Cost of a leg: the weighted sum of squared errors, each divided by its tolerance.

    ``forward`` and ``backward`` start with radius [DU], angle [deg], radial and tangential
    velocity [DU/TU] at the match point. ``flight_time`` [TU] is that of both arcs together.
    """
    cost = 0.0
    for i in range(4):
        gap = forward[i] - backward[i]
        if i == 1:
            gap = angle_gap(gap)
        cost += setup.weights[i] * (gap**2 / setup.tolerances[i] ** 2)
    wanted = setup.times_of_flight[leg] * 86400 / TU
    return cost + setup.time_weight * ((flight_time - wanted) ** 2 / setup.time_tolerance**2)


@compiled
def angle_gap(difference):
    """Difference of two angles the short way around the circle, -180 to 180 deg."""
    return difference - 360 * np.rint(difference / 360)
