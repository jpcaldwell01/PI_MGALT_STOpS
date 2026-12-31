"""Island model: keeping the best solutions of an island and sharing them between islands."""

from typing import NamedTuple

import numpy as np

from mgalt_stops.islands.random import roulette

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


def choose_offer(options, rng, island, costs, members) -> Offer:
    """The solutions an island shares, out of ``costs`` and ``members`` that are sorted."""
    method, share = options.selection_of(island), options.share[island]
    if method == "threshold":
        chosen = costs <= share
    elif method == "natural_selection":
        chosen = slice(share)
    else:
        count = min(share, len(costs))
        if method == "random":
            chosen = rng.choice(len(costs), count, replace=False)
        else:
            chosen = roulette(rng, costs, count, method.removesuffix("_weighted"))
        chosen = np.sort(chosen)
    return Offer(costs[chosen].copy(), members[chosen].copy())


def receive_offers(options, rng, offers, migration, island, members):
    """Replace the first members by different solutions that connected islands offered in a round."""
    received = {}
    for giver, offer in enumerate(offers[migration]):
        if offer is not None and options.connections[giver][island]:
            received.update(zip(*offer, strict=True))
    chosen = _choose_received(options, rng, island, sorted(received))[: len(members)]
    for i, cost in enumerate(chosen):
        members[i] = received[cost]
    return members


def _choose_received(options, rng, island, costs):
    """The costs of the solutions that an island takes in, out of all that it is offered, best first."""
    method, receive = options.replacement_of(island), options.receive[island]
    if method == "all":
        return costs
    if method == "random_n":
        return [costs[i] for i in rng.permutation(len(costs))[:receive]]
    if method == "threshold_cost":
        return [cost for cost in costs if cost <= receive]
    if method == "threshold_percent":
        return costs[: int(receive * len(costs) + 0.5)]
    return costs[:receive]
