"""Memory of the best legs found so far, and reuse of them in new members."""
import numpy as np

from mgalt_stops.islands.random import random_int


class BestLegs:
    """For each leg, the members in which that leg was cheapest."""

    def __init__(self, legs: int, size: int = 100, probability: float = 0.05):
        self.size = size
        self.probability = probability      # of replacing a leg of a new member
        self.members: list[list[np.ndarray]] = [[] for _ in range(legs)]
        self.leg_costs: list[list[np.ndarray]] = [[] for _ in range(legs)]

    def remember(self, members, leg_costs):
        for leg, (kept, kept_costs) in enumerate(zip(self.members, self.leg_costs, strict=True)):
            for member, costs in zip(members, leg_costs, strict=True):
                if len(kept) < self.size:
                    kept.append(member.copy())
                    kept_costs.append(costs.copy())
                    continue
                worst = np.argmax([c[leg] for c in kept_costs])
                if costs[leg] < kept_costs[worst][leg]:
                    kept[worst], kept_costs[worst] = member.copy(), costs.copy()

    def pick(self, rng, leg):
        """A random remembered member for a leg."""
        return self.members[leg][random_int(rng, 0, len(self.members[leg]) - 1)]


def departure_order(member, legs):
    """Indices of the departure dates, latest first. They are the largest numbers of a member."""
    return np.argsort(member)[::-1][:legs]


def substitute_first_legs(memory: BestLegs, rng, member, order):
    """Replace each leg but the last by a remembered one, with the memory's probability."""
    for i in range(len(order) - 1, 0, -1):
        if rng.random() <= memory.probability:
            genes = slice(order[i], order[i - 1])
            member[genes] = memory.pick(rng, len(order) - 1 - i)[genes]


def substitute_last_leg(memory: BestLegs, rng, member, order):
    if rng.random() <= memory.probability:
        member[order[0]:] = memory.pick(rng, len(order) - 1)[order[0]:]
