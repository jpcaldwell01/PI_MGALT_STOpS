"""Island model: keeping the best solutions of an island and sharing them between islands."""

from typing import NamedTuple

import numpy as np

NO_COST = 999999999999999999999.0


class Offer(NamedTuple):
    """Solutions an island shares after a migration round, best first."""

    costs: np.ndarray
    members: np.ndarray


def empty_offers(options):
    """Offers by [migration][island]."""
    return [[None] * len(options.algorithms) for _ in range(options.migrations + 1)]


class BestSolutions:
    """The best distinct costs an island has seen, with their members and leg costs, in no order."""

    def __init__(self, size, genes, legs):
        self.costs = np.full(size, NO_COST)
        self.members = np.zeros((size, genes))
        self.leg_costs = np.zeros((size, legs))

    def update(self, costs, members, leg_costs):
        """Let better members replace the worst ones. Costs that are already there are skipped."""
        for i in np.argsort(costs):
            worst = np.argmax(self.costs)
            if costs[i] < self.costs[worst] and costs[i] not in self.costs:
                self.costs[worst], self.members[worst], self.leg_costs[worst] = costs[i], members[i], leg_costs[i]

    def ranked(self):
        """Costs and members, best first."""
        order = np.argsort(self.costs)
        return self.costs[order], self.members[order]


def offer_best(options, island, costs, members) -> Offer:
    """The solutions an island shares, out of ``costs`` and ``members`` that are sorted.

    Known issue: with fewer solutions than wanted this writes to ``options.share``, which
    fails for the tuples of the presets.
    """
    if options.share[island] > len(members):
        options.share[island] = len(members)
    count = options.share[island]
    return Offer(costs[:count].copy(), members[:count].copy())


def receive_best(options, offers, migration, island, members):
    """Replace the first members by the best solutions the other islands offered in a round.

    Known issues: the list is sized by the wrong part of the connection matrix, so with missing
    connections it can hold empty members of cost 0; and a population as small as the number of
    received solutions fails.
    """
    given = offers[migration]
    if given[island] is None:
        return members
    size = sum(options.connections[migration]) * options.share[island]
    costs, shared = np.zeros(size), np.zeros((size, members.shape[1]))
    count = 0
    for giver, offer in enumerate(given):
        if offer is None or not options.connections[giver][island]:
            continue
        for cost, member in zip(*offer, strict=True):
            costs[count], shared[count] = cost, member
            count += 1
    shared = shared[np.argsort(costs)]
    for i in range(min(options.receive[island], len(members) + 1)):
        members[i] = shared[i]
    return members
