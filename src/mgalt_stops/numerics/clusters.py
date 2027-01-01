"""Clusters of points by density, as the DBSCAN of scikit-learn finds them, but with little memory.

The method is that of M. Ester et al. (1996), see section 5.1.2 of the thesis.

scikit-learn keeps a list of all pairs of neighbours. The long presets have 34,500 or 81,000 points, most of them in a
few small places and often equal, and the list takes 6 to 24 GB. Here equal points count as one with a weight, and
neighbours are looked up again each time instead of kept. The memory only grows with the number of points.
"""

import numpy as np

from mgalt_stops.numerics.compiled import compiled


def find_clusters(points, radius, neighbours):
    """Number of the cluster of each of the ``points`` (count, dimensions), or -1 for none.

    A point with at least ``neighbours`` points up to ``radius`` away, itself included, is the core of a cluster.
    Cores up to ``radius`` apart share their cluster. Other points that close to a core belong to its cluster, and
    to the one with the lowest number if there are several. Clusters are numbered in the order of their first core.
    """
    # The widest dimension goes first, because the search only parts points by the first one. Distances stay the same
    points = points[:, np.argsort(points.min(axis=0) - points.max(axis=0))]
    places, first, place, counts = np.unique(points, axis=0, return_index=True, return_inverse=True, return_counts=True)
    # np.unique sorts by the first dimension, which the search needs. The numbers follow the order of ``points``
    clusters = _find(np.ascontiguousarray(places, dtype=float), counts, first, float(radius), neighbours)
    found = np.unique(clusters[clusters >= 0])
    return np.where(clusters < 0, -1, np.searchsorted(found, clusters))[place.ravel()]


@compiled
def _find(places, counts, first, radius, neighbours):
    """For each place the lowest index in ``first`` of a core of its cluster, or -1.

    ``places`` must be sorted by their first dimension, so that only those around a place in the list can be near it.
    """
    total = len(places)
    starts = _window_starts(places, radius)
    is_core = np.empty(total, dtype=np.bool_)
    for i in range(total):
        is_core[i] = _is_core(places, counts, i, starts[i], radius, neighbours)

    # Spread from core to core. A core that is reached leaves the search, so that it is found only once
    clusters = np.full(total, -1)
    follower = np.arange(total + 1)  # leads to the next core that is not reached yet, or to ``total``
    for i in range(total):
        if not is_core[i]:
            follower[i] = i + 1
    members = np.empty(total, dtype=np.int64)
    for seed in range(total):
        if not is_core[seed] or clusters[seed] >= 0:
            continue
        members[0], found, lowest = seed, 1, first[seed]
        follower[seed], clusters[seed] = seed + 1, 0
        done = 0
        while done < found:
            i = members[done]
            done += 1
            j = _next(follower, starts[i])
            while j < total and places[j, 0] - places[i, 0] <= radius:
                if _square(places, i, j) <= radius * radius:
                    members[found] = j
                    found += 1
                    lowest = min(lowest, first[j])
                    follower[j], clusters[j] = j + 1, 0
                j = _next(follower, j + 1)
        for k in range(found):
            clusters[members[k]] = lowest

    for i in range(total):
        if not is_core[i]:
            j = starts[i]
            while j < total and places[j, 0] - places[i, 0] <= radius:
                is_lower = is_core[j] and (clusters[i] < 0 or clusters[j] < clusters[i])
                if is_lower and _square(places, i, j) <= radius * radius:
                    clusters[i] = clusters[j]
                j += 1
    return clusters


@compiled
def _window_starts(places, radius):
    """For each place the first one in the list that can be near it."""
    starts = np.zeros(len(places), dtype=np.int64)
    start = 0
    for i in range(len(places)):
        while places[i, 0] - places[start, 0] > radius:
            start += 1
        starts[i] = start
    return starts


@compiled
def _is_core(places, counts, i, start, radius, neighbours):
    """Whether a place has enough points around it. Stops counting when it has."""
    near, j = 0, start
    while j < len(places) and places[j, 0] - places[i, 0] <= radius:
        if _square(places, i, j) <= radius * radius:
            near += counts[j]
            if near >= neighbours:
                return True
        j += 1
    return False


@compiled
def _square(places, i, j):
    """Square of the distance between two places."""
    total = 0.0
    for k in range(places.shape[1]):
        total += (places[i, k] - places[j, k]) ** 2
    return total


@compiled
def _next(follower, i):
    """The first core from ``i`` on that is not reached yet, or the number of places.

    Halves the way for the next search (path halving), so that long rows of reached cores are not walked through again.
    """
    while follower[i] != i:
        follower[i] = follower[follower[i]]
        i = follower[i]
    return i
