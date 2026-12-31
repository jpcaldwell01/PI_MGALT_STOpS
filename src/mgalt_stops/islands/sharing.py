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
        self.leg_costs = np.full((size, legs), NO_COST)

    def update(self, costs, members, leg_costs):
        """Let better members replace the worst ones. Costs that are already there are skipped."""
        for i in np.argsort(costs):
            worst = np.argmax(self.costs)
            if costs[i] < self.costs[worst] and costs[i] not in self.costs:
                self.costs[worst], self.members[worst], self.leg_costs[worst] = costs[i], members[i], leg_costs[i]

    def ranked(self):
        """Costs and members, best first, without empty places."""
        order = np.argsort(self.costs)[: np.sum(self.costs < NO_COST)]
        return self.costs[order], self.members[order]


def offer_best(options, island, costs, members) -> Offer:
    """The solutions an island shares, out of ``costs`` and ``members`` that are sorted."""
    count = options.share[island]
    return Offer(costs[:count].copy(), members[:count].copy())


def receive_best(options, offers, migration, island, members):
    """Replace the first members by the best different solutions that connected islands offered in a round."""
    received = {}
    for giver, offer in enumerate(offers[migration]):
        if offer is not None and options.connections[giver][island]:
            received.update(zip(*offer, strict=True))
    count = min(options.receive[island], len(members), len(received))
    for i, cost in enumerate(sorted(received)[:count]):
        members[i] = received[cost]
    return members
