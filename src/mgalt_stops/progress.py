"""Progress of a run. Pass any function that takes a ``Progress`` to follow a run live."""

import logging
from collections.abc import Callable
from dataclasses import dataclass

from mgalt_stops.colors import short_number
from mgalt_stops.problem import Problem
from mgalt_stops.solvers.result import Evaluation

log = logging.getLogger(__name__)

SECOND_STAGE = "PROPELLANT"


@dataclass(frozen=True)
class Progress:
    """State of a run after one step of an island."""

    migration: int  # 0 is the round before the first migration
    migrations: int
    island: int  # from 0, in the order of the mission's algorithms
    islands: int
    # 'GA', 'DE', 'PSO', 'MBH', 'LM', 'SURROGATE' or 'GENERATIVE'. With the goal 'propellant' also 'PROPELLANT', for the
    # second stage after the last island. Then ``island`` is the number of islands
    algorithm: str
    # 'generation', for MBH 'global search', 'global basins', 'local search', 'local basins', or 'trajectory' for
    # PROPELLANT, which improves one after the other, or several at the same time
    phase: str
    step: int  # from 1. PROPELLANT also tells when it starts, with 0
    steps: int
    # Of this step. With the goal 'propellant' a closed trajectory counts as what it burns, see ``Problem.scores``,
    # except in the LM, SURROGATE and GENERATIVE islands
    best_cost: float
    mean_cost: float
    evaluations: int  # by this island in this migration so far
    # Only from SURROGATE: how well its model foretold which of the latest descents would end at a low cost, before it
    # learned from them. A rank correlation: 1 is a perfect order, 0 no better than chance. None until this is known
    model_quality: float | None = None
    # Lowest score of this island in this migration so far, see ``Problem.scores``: the cost, or with the goal
    # 'propellant' the share of the mass at launch that is burned, if the trajectory is closed. For every island
    best_score: float | None = None
    # Calculates the trajectory with that score. Costs about as much as one more evaluation, and does not change the run
    best_trajectory: Callable[[], Evaluation] | None = None
    problem: Problem | None = None  # what is solved, for example for ``Problem.is_closed`` and ``describe_flight``


ProgressCallback = Callable[[Progress], None]


def short_score(goal: str, score: float) -> str:
    """'1.8e-08' for a cost, '19.51 %' for the propellant of a closed trajectory. See ``Problem.scores``."""
    return f"{100 * score:.2f} %" if goal == "propellant" and score < 1 else short_number(score)


def describe_score(goal: str, score: float) -> str:
    """'cost 1.8e-08' or 'propellant 19.51 %', see ``short_score``."""
    return f"{'propellant' if goal == 'propellant' and score < 1 else 'cost'} {short_score(goal, score)}"


def log_progress(progress: Progress):
    """Write one line for each step to the log. This is what ``optimize`` does if it gets no other function."""
    p = progress
    if p.algorithm == SECOND_STAGE:
        if p.step == 0:
            log.info(
                "Saving propellant of %d trajectories, best %s", p.steps, describe_score("propellant", p.best_score)
            )
            return
        this, best = (describe_score("propellant", score) for score in (p.best_cost, p.best_score))
        log.info("Saving propellant: trajectory %d of %d, %s, best %s", p.step, p.steps, this, best)
        return
    quality = "" if p.model_quality is None else f"  model quality {p.model_quality:.2f}"
    log.info(
        "migration %d/%d  island %d/%d %-3s  %s %d/%d  best %.6g  mean %.6g  evaluations %d%s",
        p.migration,
        p.migrations,
        p.island + 1,
        p.islands,
        p.algorithm,
        p.phase,
        p.step,
        p.steps,
        p.best_cost,
        p.mean_cost,
        p.evaluations,
        quality,
    )
