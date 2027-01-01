"""Progress of a run. Pass any function that takes a ``Progress`` to follow a run live."""

import logging
from collections.abc import Callable
from dataclasses import dataclass

log = logging.getLogger(__name__)


@dataclass(frozen=True)
class Progress:
    migration: int  # 0 is the round before the first migration
    migrations: int
    island: int  # from 0, in the order of the mission's algorithms
    islands: int
    algorithm: str  # 'GA', 'DE', 'PSO', 'MBH', 'LM', 'SURROGATE' or 'GENERATIVE'
    phase: str  # 'generation', or for MBH 'global search', 'global basins', 'local search', 'local basins'
    step: int  # from 1
    steps: int
    # Of this step. With the goal 'propellant' a closed trajectory counts as what it burns, see ``Problem.scores``,
    # except in the LM, SURROGATE and GENERATIVE islands
    best_cost: float
    mean_cost: float
    evaluations: int  # by this island in this migration so far
    # Only from SURROGATE: how well its model foretold which of the latest descents would end at a low cost, before it
    # learned from them. A rank correlation: 1 is a perfect order, 0 no better than chance. None until this is known
    model_quality: float | None = None


ProgressCallback = Callable[[Progress], None]


def log_progress(progress: Progress):
    p = progress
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
