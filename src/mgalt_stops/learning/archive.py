"""The evaluations made so far, as examples for a model."""

import numpy as np


def match_gaps(setup, evaluations) -> np.ndarray:
    """The four errors of each leg at the match point, with their signs (members, legs, 4).

    Each is divided by its tolerance and weighted, so the squares of a leg add up to its cost, except for
    the part for the flight time. nan for failed integrations.
    """
    gaps = np.full((len(evaluations), setup.legs, 4), np.nan)
    solved = [i for i, evaluation in enumerate(evaluations) if evaluation.dates is not None]
    if solved:
        ends = np.array([(evaluations[i].forward_end, evaluations[i].backward_end) for i in solved])
        difference = ends[:, 0, :, :4] - ends[:, 1, :, :4]
        difference[:, :, 1] -= 360 * np.rint(difference[:, :, 1] / 360)
        gaps[solved] = difference * np.sqrt(setup.weights) / setup.tolerances
    return gaps


class Archive:
    """The best different members that any island has evaluated, with their costs and gaps, best first.

    Failed integrations are left out: they have no gaps to learn from.
    """

    def __init__(self, setup, genes: int, capacity: int):
        self.capacity = capacity
        self._setup = setup
        self.costs = np.empty(0)
        self.members = np.empty((0, genes))
        self.gaps = np.empty((0, setup.legs, 4))

    def __len__(self):
        return len(self.costs)

    def add(self, evaluations):
        """Remember evaluations. Costs that are already there are skipped, as in ``BestSolutions``."""
        gaps = match_gaps(self._setup, evaluations)
        costs = np.array([evaluation.cost for evaluation in evaluations], dtype=float)
        members = np.array([evaluation.member for evaluation in evaluations]).reshape(len(costs), -1)
        solved = np.isfinite(gaps).all(axis=(1, 2)) & np.isfinite(costs)
        if not solved.any():
            return
        costs, first = np.unique(np.concatenate((self.costs, costs[solved])), return_index=True)
        chosen = first[: self.capacity]
        self.costs = costs[: self.capacity]
        self.members = np.vstack((self.members, members[solved]))[chosen]
        self.gaps = np.concatenate((self.gaps, gaps[solved]))[chosen]
