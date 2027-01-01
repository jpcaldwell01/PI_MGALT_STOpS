"""Cost of a trajectory: how far the forward and backward arcs miss each other, section 2.3 of the thesis.

The thesis subtracts the squared difference from the wanted flight time where the flight is too long, Eq. 2.18. Here it
is always added, so that neither shorter nor longer flights are rewarded.
"""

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


def scaled_gaps(setup, differences):
    """Differences (..., 4) between states at the match point, angles the short way around, in units in which the
    sum of their squares is the cost of ``match_cost``, except for the part for the flight time."""
    differences = np.array(differences, dtype=float)
    differences[..., 1] = angle_gap(differences[..., 1])
    return differences * np.sqrt(setup.weights) / setup.tolerances


def flight_time_slope(setup):
    """Change per day of flight of the number whose square is the cost of the flight time."""
    return np.sqrt(setup.time_weight) * 86400 / TU / setup.time_tolerance


@compiled
def angle_gap(difference):
    """Difference of two angles the short way around the circle, -180 to 180 deg."""
    return difference - 360 * np.rint(difference / 360)
