"""Surrogate island: the searches of the LM island, with starts that a model has chosen.

Most descents of the LM island end in a local minimum where the arcs do not meet. Whether one closes the gaps depends
on where it begins: on the dates above all, and on the thrust. This island learns from every finished descent
of the run, its own and those of the other islands that follow derivatives, how low a descent from a given start ends.
For a new search it then

1. draws many random members, ``SurrogateOptions.pool``. That costs no evaluations,
2. lets the model predict where a descent from each of them would end, and keeps the best few,
3. evaluates these with the solver and starts from the one with the lowest cost, as the LM island does.

A descent takes some hundred evaluations, so a better start is worth much more than it costs. The first searches start
like those of the LM island, because there is nothing to learn from yet. Some later ones do too, so that the model
also hears about places that it does not like.

Predictions only decide where to start. Every cost that the island keeps, reports or shares comes from the solver.
"""

import numpy as np

from mgalt_stops.islands.island import IslandResult, IslandRun
from mgalt_stops.islands.lm import Searches, random_candidates, run_searches
from mgalt_stops.learning.encoding import encode
from mgalt_stops.learning.regression import Regression

FEWEST_DESCENTS = 40  # before that, there is no model
GROWTH = 1.2  # more descents than the last time, before the model learns again from all of them
COSTS = 1, 1e8  # all lower costs count as closed, and all higher ones as equally bad


def run_surrogate(run: IslandRun) -> IslandResult:
    """One turn of the island."""
    return run_searches(_ChosenStarts(run, run.problem.mission.surrogate))


class _ChosenStarts(Searches):
    """Searches that start from the candidates that the model likes best."""

    def __init__(self, run, options):
        self.model, self.learned = Regression(options.hidden, options.copies, run.rng), 0
        super().__init__(run, options)

    def candidates(self, searches):
        """``options.candidates`` members for each new search, the best of ``options.pool`` by the model."""
        problem, options, rng = self.problem, self.options, self.run.rng
        self._learn()
        if not self.learned:
            return random_candidates(problem, rng, searches * options.candidates, options.turn_rate)
        pool = random_candidates(problem, rng, searches * options.pool, options.turn_rate)
        predicted = self.model(encode(problem, pool)).reshape(options.pool, searches)
        predicted[:, rng.random(searches) < options.unguided] = 0  # all the same, so the first ones are taken
        best = np.argsort(predicted, axis=0, kind="stable")[: options.candidates]
        return pool[(best * searches + np.arange(searches)).ravel()]

    def _learn(self):
        """Learn from all descents so far, if there are many more than the last time."""
        experience, options = self.problem.experience, self.options
        if len(experience) < max(FEWEST_DESCENTS, GROWTH * self.learned):
            return
        starts, _, costs = experience.descents()
        inputs, targets = encode(self.problem, starts), np.log10(np.clip(costs, *COSTS))
        if self.learned:  # the new ones are a fair test: the model has not seen them
            self.model_quality = rank_correlation(self.model(inputs[self.learned :]), targets[self.learned :])
        self.model.fit(inputs, targets, options.epochs)
        self.learned = len(costs)


def rank_correlation(predicted, real):
    """Spearman's: 1 if both put the members in the same order, 0 for no relation."""
    if len(real) < 2 or np.ptp(predicted) == 0 or np.ptp(real) == 0:
        return 0.0
    ranks = [np.argsort(np.argsort(values)) for values in (predicted, real)]
    return float(np.corrcoef(ranks)[0, 1])
