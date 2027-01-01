"""Memory of the best legs found so far, and reuse of them in new members.

This is Best Leg Tracking, sections 6.2.1 and 6.3 of the thesis. A member with one good and one bad leg has a high
cost, so an algorithm drops it, and its good leg with it. The memory keeps the 100 best of each leg, of all islands
together.
"""

import numpy as np

from mgalt_stops.islands.random import random_int


class BestLegs:
    """For each leg, the members in which that leg was cheapest."""

    def __init__(self, legs: int, size: int = 100, probability: float = 0.05):
        self.size = size
        self.probability = probability  # of replacing a leg of a new member
        self.members: list[list[np.ndarray]] = [[] for _ in range(legs)]
        self.leg_costs: list[list[np.ndarray]] = [[] for _ in range(legs)]

    def remember(self, members, leg_costs):
        """Keep the members whose legs are cheaper than the most expensive ones in the memory."""
        for leg, (kept, kept_costs) in enumerate(zip(self.members, self.leg_costs, strict=True)):
            worst = _most_expensive(kept_costs, leg)
            for member, costs in zip(members, leg_costs, strict=True):
                if len(kept) < self.size:
                    kept.append(member.copy())
                    kept_costs.append(costs.copy())
                elif costs[leg] < kept_costs[worst][leg]:
                    kept[worst], kept_costs[worst] = member.copy(), costs.copy()
                else:
                    continue
                worst = _most_expensive(kept_costs, leg)

    def pick(self, rng, leg):
        """A random remembered member for a leg."""
        return self.members[leg][random_int(rng, 0, len(self.members[leg]) - 1)]


def _most_expensive(kept_costs, leg):
    """Index of the remembered member in which ``leg`` costs most, or None if the memory is empty."""
    return max(range(len(kept_costs)), key=lambda i: kept_costs[i][leg], default=None)


def substitute_legs(memory: BestLegs, rng, member, layout):
    """Replace each leg by a remembered one, with the memory's probability. Changes ``member``.

    A leg brings its own departure date, so the dates have to be repaired afterwards.
    """
    for leg in range(layout.legs):
        if rng.random() <= memory.probability and memory.members[leg]:
            genes = layout.leg_genes(leg)
            member[genes] = memory.pick(rng, leg)[genes]
