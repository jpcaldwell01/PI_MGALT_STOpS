"""Random numbers. Every function takes a ``numpy.random.Generator``."""

import numpy as np


def random_int(rng, low, high):
    """Whole number from low to high, both included."""
    return round(low - 0.5 + (high - low + 1) * rng.random())


def random_float(rng, low, high, size=None):
    """Numbers from low to high, which can be arrays of ``size``."""
    return low + (high - low) * rng.random(size)


def roulette(rng, costs, count, weight):
    """Different indices of ``count`` members, picked with a better chance for lower costs.

    With the ``weight`` 'cost', the chance is proportional to how far a cost lies below the highest one.
    With 'rank', it falls evenly from the best member to the worst. After each pick the rest take part
    in the next one. The worst member has no chance for 'cost', unless there are no others left.
    """
    costs = np.asarray(costs, dtype=float)
    if weight == "rank":
        weights = np.empty(len(costs))
        weights[np.argsort(costs)] = np.arange(len(costs), 0, -1)
    else:
        weights = costs.max() - costs
    available = list(range(len(costs)))
    picked = []
    for _ in range(count):
        edges = np.cumsum(weights[available])
        if edges[-1] > 0:
            place = int(np.searchsorted(edges, rng.random() * edges[-1], side="right"))
        else:
            place = random_int(rng, 0, len(available) - 1)
        picked.append(available.pop(place))
    return np.array(picked, dtype=int)
