"""What every island gets and returns."""

from dataclasses import dataclass, field

import numpy as np

from mgalt_stops.islands.sharing import BestSolutions, Offer, choose_offer, receive_offers
from mgalt_stops.problem import Problem, evaluate_all
from mgalt_stops.progress import Progress, ProgressCallback


@dataclass
class IslandResult:
    """What an island has found. With the goal 'propellant' the costs are scores, see ``Problem.scores``."""

    costs: np.ndarray  # best costs found, sorted
    members: np.ndarray  # with those costs
    evaluations: int
    best_costs: np.ndarray  # best cost of each generation
    mean_costs: np.ndarray
    all_costs: np.ndarray  # every cost, for plots and statistics
    all_leg_costs: np.ndarray
    model_quality: np.ndarray | None = None  # of each step, see ``Progress``. nan before there is a model


@dataclass
class IslandRun:
    """One turn of one island: its input, and the record it keeps."""

    problem: Problem
    rng: np.random.Generator
    offers: list[list[Offer | None]]
    migration: int
    island: int
    on_progress: ProgressCallback
    evaluations: int = 0
    best_costs: list[float] = field(default_factory=list)
    mean_costs: list[float] = field(default_factory=list)
    all_costs: list[np.ndarray] = field(default_factory=list)
    all_leg_costs: list[np.ndarray] = field(default_factory=list)
    model_quality: list[float | None] = field(default_factory=list)

    @property
    def options(self):
        return self.problem.mission.islands

    def add_shared(self, members):
        """Mix in what the islands offered in the round before."""
        if self.migration == 0:
            return members
        return receive_offers(self.options, self.rng, self.offers, self.migration - 1, self.island, members)

    def evaluate(self, members):
        """Scores and leg scores of all members, counted. They are costs, unless the mission has another goal."""
        self.evaluations += len(members)
        return self.problem.scores(evaluate_all(self.problem, members))

    def record(self, costs, leg_costs):
        self.all_costs.append(np.array(costs))
        self.all_leg_costs.append(np.array(leg_costs))

    def report(self, phase, step, steps, costs, model_quality=None):
        options = self.options
        self.on_progress(
            Progress(
                self.migration,
                options.migrations,
                self.island,
                len(options.algorithms),
                options.algorithms[self.island],
                phase,
                step,
                steps,
                float(min(costs)),
                float(np.mean(costs)),
                self.evaluations,
                model_quality,
            )
        )

    def report_generation(self, step, steps, costs, model_quality=None):
        self.best_costs.append(min(costs))
        self.mean_costs.append(np.mean(costs))
        self.model_quality.append(model_quality)
        self.report("generation", step, steps, costs, model_quality)

    def finish(self, best: BestSolutions) -> IslandResult:
        """Offer the best solutions to the other islands and close the record."""
        costs, members = best.ranked()
        self.offers[self.migration][self.island] = choose_offer(self.options, self.rng, self.island, costs, members)
        return IslandResult(
            costs,
            members,
            self.evaluations,
            np.array(self.best_costs),
            np.array(self.mean_costs),
            np.concatenate(self.all_costs),
            np.vstack(self.all_leg_costs),
            np.array(self.model_quality, dtype=float) if set(self.model_quality) - {None} else None,
        )
