"""Cost of a trajectory: how far the forward and backward arcs miss each other."""

import numpy as np

from mgalt_stops.solvers.setup import TU, SolverSetup


def match_costs(setup: SolverSetup, forward, backward, times):
    """Cost of each leg: the weighted sum of squared errors, each divided by its tolerance.

    ``forward`` and ``backward`` hold radius [DU], angle [deg], radial and tangential
    velocity [DU/TU] at the match point, one row per leg. ``times`` (legs, 2) are the flight
    times of both arcs [TU].
    """
    gaps = np.array(forward) - np.array(backward)
    gaps[:, 1] = angle_gap(gaps[:, 1])
    costs = np.zeros(setup.legs)
    for i, (tolerance, weight) in enumerate(zip(setup.tolerances, setup.weights, strict=True)):
        costs = costs + weight * (gaps[:, i] ** 2 / tolerance**2)
    wanted = setup.times_of_flight * 86400 * (1 / TU)
    return costs + setup.time_weight * ((times[:, 0] + times[:, 1] - wanted) ** 2 / setup.time_tolerance**2)


def angle_gap(difference):
    """Difference of two angles the short way around the circle, -180 to 180 deg."""
    return difference - 360 * np.round(difference / 360)
