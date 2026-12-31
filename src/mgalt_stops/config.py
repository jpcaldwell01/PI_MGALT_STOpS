"""The complete description of a mission: what the user chooses before a run."""
import logging
from collections.abc import Sequence
from dataclasses import dataclass, field
from datetime import datetime

from mgalt_stops.ephemeris.constants import BODIES
from mgalt_stops.ephemeris.dates import to_jd
from mgalt_stops.ephemeris.tables import FIRST_JD, LAST_JD
from mgalt_stops.options import (
    CostOptions,
    DEOptions,
    GAOptions,
    IslandOptions,
    MBHOptions,
    PSOOptions,
    ThrustOptions,
    check_choice,
)
from mgalt_stops.solvers.setup import DIRECT, INDIRECT

log = logging.getLogger(__name__)


@dataclass
class Mission:
    bodies: Sequence[str]                   # departure, flybys and arrival, e.g. ("Earth", "Mars", "Jupiter")
    window_start: datetime                  # earliest launch
    window_end: datetime                    # latest launch
    times_of_flight: Sequence[float]        # wanted for each leg [days]
    time_margins: Sequence[tuple[float, float]]     # allowed days less and more, for each leg
    thrust: ThrustOptions
    islands: IslandOptions
    ga: GAOptions | None = None
    de: DEOptions | None = None
    pso: PSOOptions | None = None
    mbh: MBHOptions | None = None
    solver: str = INDIRECT                  # or DIRECT
    cost: CostOptions = field(default_factory=CostOptions)
    ephemeris: str = "JPL_Horizons"
    constraint_pruning: bool = False        # limits thrust angles; for the direct solver
    cluster_pruning: bool = True            # limits dates to clusters found by DE; for longer runs
    best_leg_tracking: bool = True          # lets algorithms reuse the best legs found so far
    parallel: bool = True
    workers: int = -1                       # processes of a parallel run, -1 for one per core

    def __post_init__(self):
        self.validate()

    @property
    def legs(self) -> int:
        return len(self.bodies) - 1

    @property
    def date_span(self) -> tuple[float, float]:
        """Julian dates of the earliest launch and the latest arrival."""
        longest = sum(self.times_of_flight) + sum(margin[1] for margin in self.time_margins)
        return to_jd(self.window_start), to_jd(self.window_end) + longest

    def validate(self):
        """Raise ValueError or NotImplementedError for options that cannot work.

        Moves MBH behind the other islands if best legs are tracked, because it needs their
        results. Known issue: this never ends if every island is MBH.
        """
        for body in self.bodies:
            check_choice("body", body, tuple(BODIES))
        if not self.legs == len(self.times_of_flight) == len(self.time_margins):
            raise ValueError(f"{len(self.bodies)} bodies need {self.legs} times of flight and margins, "
                             f"not {len(self.times_of_flight)} and {len(self.time_margins)}")
        check_choice("solver", self.solver, (INDIRECT, DIRECT), ("LT_IN_FSM_2D", "LT_DIR_FSM_2D"))
        check_choice("ephemeris", self.ephemeris, ("JPL_Horizons",), ("jplEphem",))
        for name in ("constraint_pruning", "cluster_pruning", "best_leg_tracking", "parallel"):
            if not isinstance(getattr(self, name), bool):
                raise ValueError(f"{name} must be True or False, not {getattr(self, name)!r}")
        for options in (self.thrust, self.islands, self.ga, self.de):
            if options is not None:
                options.validate()
        if self.solver == INDIRECT and self.thrust.method == "variable":
            raise ValueError("the indirect solver does not support variable thrust")
        if self.mbh is not None:
            self._check_mbh_percentages()
        self._check_dates()
        if self.legs == 1 and self.best_leg_tracking:
            log.warning("Best leg tracking has no use for a single leg.")
        if self.best_leg_tracking:
            while self.islands.algorithms[0] == "MBH":
                self.islands.algorithms.append(self.islands.algorithms.pop(0))

    def _check_mbh_percentages(self):
        rounds = self.islands.migrations + 1
        counts = len(self.mbh.feasibility_percent), len(self.mbh.perturbation_percent)
        if min(counts) < rounds:
            raise ValueError(f"MBH needs {rounds} feasibility and perturbation percentages "
                             f"(one more than the migrations), not {counts[0]} and {counts[1]}")
        if max(counts) > rounds:
            log.warning("MBH only uses the first %d of its feasibility and perturbation percentages.", rounds)

    def _check_dates(self):
        first, last = self.date_span
        if first < FIRST_JD:
            raise ValueError("launches before 1 Jan 1970 are not supported: there is no planet data")
        if last > LAST_JD:
            raise ValueError("arrivals after 31 Dec 2030 are not supported: there is no planet data")
        if last < first:
            raise ValueError("the latest arrival is before the earliest launch")
