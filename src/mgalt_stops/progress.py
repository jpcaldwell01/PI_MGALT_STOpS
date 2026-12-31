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
    algorithm: str  # 'GA', 'DE', 'PSO' or 'MBH'
    phase: str  # 'generation', or for MBH 'global search', 'global basins', 'local search', 'local basins'
    step: int  # from 1
    steps: int
    best_cost: float  # of this step
    mean_cost: float
    evaluations: int  # by this island in this migration so far


ProgressCallback = Callable[[Progress], None]


def log_progress(progress: Progress):
    p = progress
    log.info(
        "migration %d/%d  island %d/%d %-3s  %s %d/%d  best %.6g  mean %.6g  evaluations %d",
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
    )
