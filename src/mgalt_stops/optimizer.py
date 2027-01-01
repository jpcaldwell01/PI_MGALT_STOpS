"""The island model: runs all algorithms in turn and lets them share their best solutions."""

import copy
import logging
import time
from dataclasses import dataclass

import numpy as np

from mgalt_stops.config import Mission
from mgalt_stops.islands.de import run_de
from mgalt_stops.islands.ga import run_ga
from mgalt_stops.islands.island import IslandResult, IslandRun
from mgalt_stops.islands.lm import run_lm
from mgalt_stops.islands.mbh import run_mbh
from mgalt_stops.islands.pso import run_pso
from mgalt_stops.islands.sharing import empty_offers
from mgalt_stops.islands.surrogate import run_surrogate
from mgalt_stops.problem import Problem, build_problem, evaluate_with_trajectory
from mgalt_stops.progress import ProgressCallback, log_progress
from mgalt_stops.solvers.result import Evaluation

log = logging.getLogger(__name__)

ALGORITHMS = {
    "GA": run_ga,
    "DE": run_de,
    "PSO": run_pso,
    "MBH": run_mbh,
    "LM": run_lm,
    "SURROGATE": run_surrogate,
}


@dataclass(frozen=True)
class RunResult:
    problem: Problem
    best: Evaluation  # the cheapest trajectory of the last migration
    islands: list[list[IslandResult]]  # by [migration][island]
    seconds: float

    @property
    def evaluations(self) -> int:
        return sum(island.evaluations for migration in self.islands for island in migration)


def optimize(
    mission: Mission, seed: int | np.random.Generator | None = None, on_progress: ProgressCallback = log_progress
) -> RunResult:
    """Search for the cheapest trajectory of a mission. The same seed gives the same result."""
    start = time.perf_counter()
    mission = copy.deepcopy(mission)
    mission.validate()
    problem = build_problem(mission)
    rng = np.random.default_rng(seed)

    log.info("Starting. The first run on a computer also compiles the solver, which can take a minute.")
    offers = empty_offers(mission.islands)
    results = []
    for migration in range(mission.islands.migrations + 1):
        results.append(
            [
                ALGORITHMS[name](IslandRun(problem, rng, offers, migration, island, on_progress))
                for island, name in enumerate(mission.islands.algorithms)
            ]
        )
        log.info(
            "Migration %d of %d done, best cost %.2f",
            migration,
            mission.islands.migrations,
            min(island.costs[0] for island in results[-1]),
        )

    last = results[-1]
    winner = last[np.argmin([island.costs[0] for island in last])]
    return RunResult(
        problem, evaluate_with_trajectory(problem, winner.members[0]), results, time.perf_counter() - start
    )
