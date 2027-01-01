"""Ways to find the clusters of cluster pruning. Each takes the dates and returns a label for each member, or boxes.

The package has ``find_clusters`` for this. ``grid`` finds the same labels in another way, to check it. Both need memory
for the members only, and not for all pairs of neighbours as scikit-learn's DBSCAN does.
"""

import math

import numba
import numpy as np
from sklearn.cluster import DBSCAN
from sklearn.neighbors import KDTree

from mgalt_stops.islands.pruning import NEIGHBOURS, RADIUS, SMALLEST_SHARE
from mgalt_stops.numerics.clusters import find_clusters


def box(points, labels):
    """Number of large clusters, and the lower and upper limits around them, as ``prune_to_clusters`` has them."""
    names, sizes = np.unique(labels[labels >= 0], return_counts=True)
    large = names[sizes >= SMALLEST_SHARE * len(points)]
    if not len(large):
        return 0, None, None
    inside = points[np.isin(labels, large)]
    return len(large), inside.min(axis=0), inside.max(axis=0)


# --- As it was until 2026-12-31, and with fewer points ---


def all_pairs(points):
    return DBSCAN(eps=RADIUS, min_samples=NEIGHBOURS, n_jobs=-1).fit(points).labels_


def all_pairs_single_precision(points):
    """Dates near 2,459,000 are 0.25 days apart in single precision, so the first one is subtracted before."""
    return all_pairs((points - points[0]).astype(np.float32))


def unique_points(points):
    places, place, counts = np.unique(points, axis=0, return_inverse=True, return_counts=True)
    model = DBSCAN(eps=RADIUS, min_samples=NEIGHBOURS, n_jobs=-1)
    return model.fit(places, sample_weight=counts).labels_[place.ravel()]


# --- DBSCAN without the list of pairs ---


def package(points):
    return find_clusters(points, RADIUS, NEIGHBOURS)


def widest_first(points):
    """``find_clusters`` only compares members that are close in the first date, so the one that differs most goes there.

    The labels stay the same, because distances do not depend on the order of the dates.
    """
    return package(points[:, np.argsort(points.min(axis=0) - points.max(axis=0))])


def chunks(points, size=256):
    """DBSCAN with a KD-tree that lists the neighbours of a few members at a time."""
    tree = KDTree(points)
    found = np.concatenate([tree.query_radius(part, RADIUS, count_only=True) for part in _parts(points, size)])
    core = found >= NEIGHBOURS
    parent = np.arange(len(points))
    for part in _parts(np.flatnonzero(core), size):
        lists = tree.query_radius(points[part], RADIUS)
        _join(parent, core, np.repeat(part, [len(near) for near in lists]), np.concatenate(lists))
    cluster = np.array([_root(parent, i) if core[i] else len(points) for i in range(len(points))])
    roots = cluster.copy()
    for part in _parts(np.flatnonzero(~core), size):
        for i, near in zip(part, tree.query_radius(points[part], RADIUS), strict=True):
            cluster[i] = roots[near].min()  # the members that are no cores have the largest number
    names = np.unique(cluster[cluster < len(points)])
    return np.where(cluster < len(points), np.searchsorted(names, cluster), -1)


def _parts(values, size):
    return [values[i : i + size] for i in range(0, len(values), size)]


@numba.njit(cache=True)
def _join(parent, core, ones, others):
    for k in range(len(ones)):
        if core[others[k]]:
            a, b = _root(parent, ones[k]), _root(parent, others[k])
            parent[max(a, b)] = min(a, b)


def grid(points):
    """DBSCAN with cells so small that all members of a cell are neighbours.

    So a cell with enough members is part of a cluster as a whole. Other members count their neighbours in the cells
    around, and stop when they have enough. Two cells belong together as soon as one pair of cores is close.
    """
    points = np.ascontiguousarray(points, dtype=np.float64)
    columns = points.shape[1]
    side = RADIUS / math.sqrt(columns) * (1 - 1e-9)
    low = points.min(axis=0)
    widest = np.argsort(low - points.max(axis=0))  # the first column sorts the cells: the more different, the better
    cells = np.floor((points[:, widest] - low[widest]) / side).astype(np.int64)
    order = np.lexsort(cells.T[::-1])
    cells = cells[order]
    starts = np.flatnonzero(np.r_[True, np.any(cells[1:] != cells[:-1], axis=1), True])
    reach = math.ceil(RADIUS / side)
    return _connect(points[order], order, starts, cells[starts[:-1], 0], reach, RADIUS**2, NEIGHBOURS)


@numba.njit(cache=True)
def _connect(points, order, starts, slices, reach, limit, needed):
    """``starts`` has the first member of each cell and the end, ``order`` the numbers of the members before sorting."""
    count, cells, columns = len(points), len(starts) - 1, points.shape[1]
    low, high = np.empty((cells, columns)), np.empty((cells, columns))
    found = np.empty(count, np.int64)  # neighbours, itself included. Counting stops when there are enough
    for a in range(cells):
        for k in range(columns):
            column = points[starts[a] : starts[a + 1], k]
            low[a, k], high[a, k] = column.min(), column.max()
        found[starts[a] : starts[a + 1]] = starts[a + 1] - starts[a]

    for a in range(cells):
        for b in range(a + 1, cells):
            if slices[b] - slices[a] > reach:
                break
            a_full, b_full = starts[a + 1] - starts[a] >= needed, starts[b + 1] - starts[b] >= needed
            if (a_full and b_full) or _gap(low[a], high[a], low[b], high[b], limit) > limit:
                continue
            for i in range(starts[a], starts[a + 1]):
                for j in range(starts[b], starts[b + 1]):
                    if found[i] >= needed and found[j] >= needed:
                        continue
                    if _distance(points, i, j, limit) <= limit:
                        found[i] += 1
                        found[j] += 1

    # A cluster has the number of its first core, so that the labels come out as in scikit-learn
    parent = np.full(cells, -1, np.int64)
    first = np.full(cells, count, np.int64)
    for a in range(cells):
        for i in range(starts[a], starts[a + 1]):
            if found[i] >= needed:
                parent[a] = a
                first[a] = min(first[a], order[i])
    for a in range(cells):
        if parent[a] < 0:
            continue
        for b in range(a + 1, cells):
            if slices[b] - slices[a] > reach:
                break
            if parent[b] < 0 or _gap(low[a], high[a], low[b], high[b], limit) > limit:
                continue
            root_a, root_b = _root(parent, a), _root(parent, b)
            if root_a != root_b and _touch(points, found, starts, low, high, a, b, limit, needed):
                if first[root_b] < first[root_a]:
                    root_a, root_b = root_b, root_a
                parent[root_b] = root_a

    # Members without enough neighbours belong to the first cluster that has a core close to them
    cluster = np.full(count, count, np.int64)
    for a in range(cells):
        if parent[a] >= 0:
            cluster[starts[a] : starts[a + 1]] = first[_root(parent, a)]
    for a in range(cells):
        for b in range(a + 1, cells):
            if slices[b] - slices[a] > reach:
                break
            a_full, b_full = starts[a + 1] - starts[a] >= needed, starts[b + 1] - starts[b] >= needed
            if (a_full and b_full) or _gap(low[a], high[a], low[b], high[b], limit) > limit:
                continue
            _claim(points, found, starts, cluster, parent, first, a, b, limit, needed)
            _claim(points, found, starts, cluster, parent, first, b, a, limit, needed)

    labels = np.full(count, -1, np.int64)
    names = np.unique(cluster)
    for i in range(count):
        if cluster[i] < count:
            labels[order[i]] = np.searchsorted(names, cluster[i])
    return labels


@numba.njit(cache=True)
def _claim(points, found, starts, cluster, parent, first, a, b, limit, needed):
    """Give members of cell a that are no cores to the cluster of cell b, if that one is first and close."""
    if parent[b] < 0:
        return
    name = first[_root(parent, b)]
    for i in range(starts[a], starts[a + 1]):
        if found[i] >= needed or cluster[i] <= name:
            continue
        for j in range(starts[b], starts[b + 1]):
            if found[j] >= needed and _distance(points, i, j, limit) <= limit:
                cluster[i] = name
                break


@numba.njit(cache=True)
def _touch(points, found, starts, low, high, a, b, limit, needed):
    for i in range(starts[a], starts[a + 1]):
        if found[i] < needed or _gap(points[i], points[i], low[b], high[b], limit) > limit:
            continue
        for j in range(starts[b], starts[b + 1]):
            if found[j] >= needed and _distance(points, i, j, limit) <= limit:
                return True
    return False


@numba.njit(cache=True)
def _root(parent, a):
    while parent[a] != a:
        parent[a] = parent[parent[a]]
        a = parent[a]
    return a


@numba.njit(cache=True)
def _distance(points, i, j, limit):
    """Squared, or something above the limit."""
    total = 0.0
    for k in range(points.shape[1]):
        total += (points[i, k] - points[j, k]) ** 2
        if total > limit:
            break
    return total


@numba.njit(cache=True)
def _gap(low_a, high_a, low_b, high_b, limit):
    """Squared distance of two boxes, or something above the limit."""
    total = 0.0
    for k in range(len(low_a)):
        gap = max(low_a[k] - high_b[k], low_b[k] - high_a[k], 0.0)
        total += gap * gap
        if total > limit:
            break
    return total


# --- Other clusters ---


def per_variable(points):
    """Clusters of each date alone. Returns a box, which holds the one of DBSCAN or is larger."""
    low, high, number = [], [], 1
    for column in points.T:
        values = np.sort(column)
        near = np.searchsorted(values, values + RADIUS, "right") - np.searchsorted(values, values - RADIUS, "left")
        cores = values[near >= NEIGHBOURS]
        if not len(cores):
            return 0, None, None
        ends = np.flatnonzero(np.diff(cores) > RADIUS)
        firsts = np.searchsorted(values, cores[np.r_[0, ends + 1]] - RADIUS, "left")
        lasts = np.searchsorted(values, cores[np.r_[ends, len(cores) - 1]] + RADIUS, "right") - 1
        large = lasts - firsts + 1 >= SMALLEST_SHARE * len(points)
        if not large.any():
            return 0, None, None
        low.append(values[firsts[large]].min())
        high.append(values[lasts[large]].max())
        number = max(number, int(large.sum()))
    return number, np.array(low), np.array(high)


def last_generations(points, population, generations=5):
    """Only the members that survived until the end. They come last."""
    points = points[-generations * population :]
    return box(points, grid(points))


def sample(points, size=5000):
    """Every member has the same chance. The numbers are fixed, so that a run can be repeated."""
    if len(points) > size:
        points = points[np.random.default_rng(0).choice(len(points), size, replace=False)]
    return box(points, all_pairs(points))
