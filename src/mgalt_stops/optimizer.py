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
    """What ``optimize`` returns: the best trajectory, and what every island found in every round."""

    problem: Problem
    # The cheapest trajectory of all rounds. With the goal 'propellant', the closed one that burns least, or the
    # cheapest if none is closed. Those that only just close come behind those whose arcs meet well
    best: Evaluation
    islands: list[list[IslandResult]]  # by [migration][island]
    seconds: float
    # Only with the goal 'propellant': ``best`` and a few other closed trajectories. Each burns more than the one
    # before, and arrives sooner. See ``Evaluation.propellant``, ``flight_time`` and ``dates``
    choices: list[Evaluation] = field(default_factory=list)
    second_stage_evaluations: int = 0  # only with the goal 'propellant'

    @property
    def evaluations(self) -> int:
        """Number of trajectories that were calculated, in all islands and in the second stage."""
        by_islands = sum(island.evaluations for migration in self.islands for island in migration)
        return by_islands + self.second_stage_evaluations


def optimize(
    mission: Mission, seed: int | np.random.Generator | None = None, on_progress: ProgressCallback = log_progress
) -> RunResult:
    """Search for the best trajectory of a mission, see ``Mission.goal``.

    This is the island model of section 3.5 of the thesis. There is one round more than there are migrations.

    ``seed`` makes a run repeatable: the same seed gives the same result, on any number of threads. Without one, every
    run is different. ``on_progress`` is called with a ``Progress`` after every step of an island.
    """
    start = time.perf_counter()
    mission = copy.deepcopy(mission)
    mission.validate()
    problem = build_problem(mission)
    rng = np.random.default_rng(seed)

    log.info("Starting. A solver that is new on this computer is compiled first, which takes about a minute.")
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
    everything = [island for migration in reversed(results) for island in migration]  # the last round counts in a draw
    winner = everything[np.argmin([island.costs[0] for island in everything])]
    members = winner.members[:1]
    if mission.goal == "propellant":
        members, closed, evaluations = least_propellant(problem, everything, on_progress)
    found = [evaluate_with_trajectory(problem, member) for member in members]
    return RunResult(problem, found[0], results, time.perf_counter() - start, found[:closed], evaluations)
