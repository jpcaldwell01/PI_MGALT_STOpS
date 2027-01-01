"""What the searches of a run have found so far, for the islands that learn from it."""

import numpy as np


class Experience:
    """Every finished descent of the islands that follow derivatives: where it began, where it ended, and that cost."""

    def __init__(self, genes: int):
        self._starts, self._ends, self._costs = [np.empty((0, genes))], [np.empty((0, genes))], [np.empty(0)]

    def __len__(self):
        return sum(len(costs) for costs in self._costs)

    def add(self, starts, ends, costs):
        """Add descents, one in each row. Those without a cost are left out."""
        solved = np.isfinite(costs)
        for kept, new in ((self._starts, starts), (self._ends, ends), (self._costs, costs)):
            kept.append(np.array(new[solved]))

    def descents(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Starts, ends and the costs of the ends, in the order in which they were found."""
        for kept in (self._starts, self._ends, self._costs):
            kept[:] = [np.concatenate(kept)]
        return self._starts[0], self._ends[0], self._costs[0]
