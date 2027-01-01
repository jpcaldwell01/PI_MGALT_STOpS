"""The island model: runs all algorithms in turn and lets them share their best solutions."""

import copy
import logging
import time
from dataclasses import dataclass, field

import numpy as np

from mgalt_stops.config import Mission
from mgalt_stops.islands.de import run_de
from mgalt_stops.islands.ga import run_ga
from mgalt_stops.islands.generative import run_generative
from mgalt_stops.islands.island import IslandResult, IslandRun
from mgalt_stops.islands.lm import run_lm
from mgalt_stops.islands.mbh import run_mbh
from mgalt_stops.islands.pso import run_pso
from mgalt_stops.islands.sharing import empty_offers
from mgalt_stops.islands.surrogate import run_surrogate
from mgalt_stops.problem import Problem, build_problem, evaluate_with_trajectory
from mgalt_stops.progress import ProgressCallback, describe_score, log_progress, short_score
from mgalt_stops.propellant import least_propellant
from mgalt_stops.solvers.result import Evaluation

log = logging.getLogger(__name__)

ALGORITHMS = {
    "GA": run_ga,
    "DE": run_de,
    "PSO": run_pso,
    "MBH": run_mbh,
    "LM": run_lm,
    "SURROGATE": run_surrogate,
    "GENERATIVE": run_generative,
}


@dataclass(frozen=True)
class RunResult:
    problem: Problem
    # The cheapest trajectory of the last migration. With the goal 'propellant', the closed one that burns least of all
    # that were found, or the cheapest if none is closed
    best: Evaluation
    islands: list[list[IslandResult]]  # by [migration][island]
    seconds: float
    # Only with the goal 'propellant': ``best`` and a few other closed trajectories. Each burns more than the one
    # before, and arrives sooner. See ``Evaluation.propellant``, ``flight_time`` and ``dates``
    choices: list[Evaluation] = field(default_factory=list)
    second_stage_evaluations: int = 0  # only with the goal 'propellant'

    @property
    def evaluations(self) -> int:
        by_islands = sum(island.evaluations for migration in self.islands for island in migration)
        return by_islands + self.second_stage_evaluations


def optimize(
    mission: Mission, seed: int | np.random.Generator | None = None, on_progress: ProgressCallback = log_progress
) -> RunResult:
    """Search for the best trajectory of a mission, see ``Mission.goal``. The same seed gives the same result."""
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
            "Migration %d of %d done, best %s (%s)",
            migration,
            mission.islands.migrations,
            describe_score(mission.goal, min(island.costs[0] for island in results[-1])),
            "; ".join(
                f"{name} {short_score(mission.goal, island.costs[0])}"
                for name, island in zip(mission.islands.algorithms, results[-1], strict=True)
            ),
        )

    closed = evaluations = 0
    last = results[-1]
    winner = last[np.argmin([island.costs[0] for island in last])]
    members = winner.members[:1]
    if mission.goal == "propellant":
        everything = [island for migration in results for island in migration]
        members, closed, evaluations = least_propellant(problem, everything, on_progress)
    found = [evaluate_with_trajectory(problem, member) for member in members]
    return RunResult(problem, found[0], results, time.perf_counter() - start, found[:closed], evaluations)
