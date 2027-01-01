"""Generative island: the searches of the LM island, with starts that a small neural network has made up.

There are many trajectories that close, in families that differ in dates and thrust. A generative model learns what such
trajectories look like and proposes new ones of every family, see ``learning.flow``. Its proposals do not close by
themselves. But a descent from them closes far more often than one from a random member. The island has two such models:

- One was trained beforehand, with the closed legs of thousands of random missions: other planets, dates, flight times,
  masses and engines. It works leg by leg, so it can serve missions that it has never seen, see ``learning.legs``. For
  random dates it proposes the thrust and the velocity at the next planet. tools/train_generator.py made it.
- The other one learns during the run, from the best trajectories that the descents of all islands have found on this
  very mission. It proposes whole members, dates included. Solutions that other islands share take part as
  well: a few searches start from them, and the model learns from where these end.

As on the LM island, each search starts from the best of a few candidates, and every cost comes from the solver.
"""

from functools import cache
from pathlib import Path

import numpy as np

from mgalt_stops.islands.island import IslandResult, IslandRun
from mgalt_stops.islands.lm import Searches, random_candidates, run_searches
from mgalt_stops.islands.population import put_best_legs, random_members
from mgalt_stops.islands.repair import repair_members
from mgalt_stops.learning.flow import Flow
from mgalt_stops.learning.legs import CHOICES, CIRCUMSTANCES, steer

TRAINED = Path(__file__).parents[1] / "learning" / "data" / "legs.npz"
CLOSED = 1  # highest cost within the tolerances
FEWEST_CLOSED = 20  # trajectories, before the island learns from them
BATCH = 64  # of them for each step of the learning
GROWTH = 2  # times as many as the last time, before it learns again


@cache
def trained_flow() -> Flow:
    """The network that comes with the package. Checked when it is read."""
    return Flow.load(TRAINED, CIRCUMSTANCES, CHOICES)


def run_generative(run: IslandRun) -> IslandResult:
    """One turn of the island."""
    return run_searches(_ProposedStarts(run, run.problem.mission.generative))


class _ProposedStarts(Searches):
    """Searches that start from what the two models propose."""

    def __init__(self, run, options):
        self.learned, self.own = 0, None  # closed trajectories that it has learned from, and the model
        super().__init__(run, options)

    def candidates(self, searches):
        """``options.candidates`` members for each new search, all of them from the same model."""
        options, rng = self.options, self.run.rng
        self._learn()
        by_own = np.zeros(searches, dtype=bool)
        if self.own is not None:
            by_own = rng.random(searches) < options.learned
        found = np.empty((options.candidates, searches, self.problem.space.layout.size))
        for chosen, propose in ((by_own, self._like_those_found), (~by_own, self._like_those_trained)):
            if chosen.any():
                found[:, chosen] = propose(options.candidates * chosen.sum()).reshape(
                    options.candidates, -1, found.shape[2]
                )
        return found.reshape(-1, found.shape[2])

    def _like_those_trained(self, count):
        """Members with random dates, steered by the network that comes with the package."""
        problem, rng = self.problem, self.run.rng
        if not self.options.trained:
            return random_candidates(problem, rng, count, self.options.turn_rate)
        members = steer(problem, rng, random_members(problem, rng, count), trained_flow().draw)
        return put_best_legs(problem, rng, repair_members(problem, members))

    def _learn(self):
        """Learn from the closed trajectories so far, if there are many more than the last time."""
        options = self.options
        if not options.learned:
            return
        _, ends, costs = self.problem.experience.descents()
        closed = np.flatnonzero(costs < CLOSED)
        if len(closed) < max(FEWEST_CLOSED, GROWTH * self.learned):
            return
        examples = self._to_numbers(ends[closed])
        self.own = Flow(0, examples.shape[1], options.hidden, self.run.rng)
        self.own.fit(np.empty((len(examples), 0)), examples, options.training, self.run.rng, batch=BATCH)
        self.learned = len(closed)

    def _like_those_found(self, count):
        """Members from the model of this run, dates included."""
        return self._to_members(self.own.draw(np.empty((count, 0)), self.run.rng))

    def _to_numbers(self, members):
        """Variables as shares of their range, and angles by cosine and sine, so that 359 and 1 deg are neighbours."""
        low, high, angles, others = self._variables()
        turns = np.radians(members[:, angles])
        return np.hstack(((members[:, others] - low[others]) / (high - low)[others], np.cos(turns), np.sin(turns)))

    def _to_members(self, numbers):
        """The way back from ``_to_numbers``."""
        low, high, angles, others = self._variables()
        count, turning = np.sum(others), np.sum(angles)
        members = np.tile(low, (len(numbers), 1))
        members[:, others] += np.clip(numbers[:, :count], 0, 1) * (high - low)[others]
        cos, sin = numbers[:, count : count + turning], numbers[:, count + turning :]
        members[:, angles] = np.degrees(np.arctan2(sin, cos)) % 360
        return repair_members(self.problem, members)

    def _variables(self):
        """Limits, and which variables are angles that may turn all the way, and which others can change."""
        low, high = self.problem.space.limits
        open_ones = self.free | (self.problem.space.switches & (high > low))
        angles = np.zeros(len(low), dtype=bool)
        angles[np.flatnonzero(self.free)[self.turns]] = True
        return low, high, angles, open_ones & ~angles
