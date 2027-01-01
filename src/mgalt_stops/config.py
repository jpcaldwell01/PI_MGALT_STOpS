"""The complete description of a mission: what the user chooses before a run."""

import logging
from collections.abc import Sequence
from dataclasses import dataclass, field, replace
from datetime import datetime
from pathlib import Path

from mgalt_stops.ephemeris.constants import BODIES
from mgalt_stops.ephemeris.dates import to_jd
from mgalt_stops.ephemeris.download import FIRST_YEAR, LAST_YEAR
from mgalt_stops.ephemeris.tables import FIRST_JD, LAST_JD
from mgalt_stops.options import (
    CostOptions,
    DEOptions,
    GAOptions,
    GenerativeOptions,
    IslandOptions,
    LMOptions,
    MBHOptions,
    PropellantOptions,
    PSOOptions,
    SurrogateOptions,
    ThrustOptions,
    check_choice,
    check_number,
    check_whole,
)
from mgalt_stops.presets import COST
from mgalt_stops.solvers.setup import DIRECT, FORWARD_ONLY, INDIRECT, LT_DIRECT, LT_INDIRECT, SEGMENTED

log = logging.getLogger(__name__)


@dataclass
class Mission:
    """What the user chooses before a run.

    Wrong values raise an error when a mission is created, and again when it is run. Each algorithm in ``islands``
    needs its options, e.g. ``de`` for DE. To change a mission, make a copy with ``dataclasses.replace``.
    """

    bodies: Sequence[str]  # departure, flybys and arrival, e.g. ("Earth", "Mars", "Jupiter")
    window_start: datetime  # earliest launch
    window_end: datetime  # latest launch
    times_of_flight: Sequence[float]  # wanted for each leg [days]
    time_margins: Sequence[tuple[float, float]]  # allowed days less and more, for each leg
    thrust: ThrustOptions
    islands: IslandOptions
    ga: GAOptions | None = None
    de: DEOptions | None = None
    pso: PSOOptions | None = None
    mbh: MBHOptions | None = None
    lm: LMOptions | None = None
    surrogate: SurrogateOptions | None = None
    generative: GenerativeOptions | None = None
    solver: str = INDIRECT  # or DIRECT; LT_INDIRECT or LT_DIRECT for a single leg
    cost: CostOptions | None = None  # default: ``presets.COST`` for the solver
    # Planet positions. 'auto': the tables of the package, 1970 to 2030, and for other dates, 1850 to 2149, a file of
    # JPL that is downloaded once. 'JPL_Horizons': only the tables. 'jplEphem': ``ephemeris_file``
    ephemeris: str = "auto"
    ephemeris_file: str | Path | None = None  # of JPL (.bsp), e.g. PlanetData/de432s.bsp of the repository
    # Lets each flyby pass on either side of the planet. Otherwise the spacecraft goes around it in the
    # direction in which planets go around the Sun, which gains speed only on the way out.
    both_flyby_sides: bool = False
    # The three performance improvements of the thesis
    constraint_pruning: bool = False  # Thruster Angle Pruning, chapter 4: limits thrust angles, for the direct solvers
    # Cluster Pruning, chapter 5: after the second round, limits all dates to where the members of DE have gathered.
    # Without a DE island, or if its members have not gathered, nothing changes
    cluster_pruning: bool = True
    best_leg_tracking: bool = True  # section 6.3: lets algorithms reuse the best legs found so far
    parallel: bool = True
    workers: int = -1  # threads of a parallel run, -1 for one per core
    # What makes a trajectory better than another. 'cost': its arcs meet more closely. 'propellant': closed ones, whose
    # arcs meet within the tolerances, win against all others, and among them the one that burns least. See
    # ``Problem.scores``. A second stage then lowers the propellant of the best, see the module ``propellant``. The
    # direct solvers can save much. With the indirect ones the engine never stops, so only a shorter flight helps
    goal: str = "cost"
    propellant: PropellantOptions = field(default_factory=PropellantOptions)  # for that goal

    def __post_init__(self):
        self._fill_in_cost()
        self.validate()

    def _fill_in_cost(self):
        """Without a choice of the user, take the cost options of the solver. Also when ``dataclasses.replace`` has
        brought along those of another solver, as long as nobody has changed them."""
        solvers = "LT" if self.solver in FORWARD_ONLY else "MGALT"
        filled_for = getattr(self.cost, "filled_for", solvers)
        if self.cost is None or (filled_for != solvers and self.cost == COST[filled_for]):
            self.cost = replace(COST[solvers])
            self.cost.filled_for = solvers

    @property
    def legs(self) -> int:
        """Number of flights from one planet to the next."""
        return len(self.bodies) - 1

    @property
    def date_span(self) -> tuple[float, float]:
        """Julian dates of the earliest launch and the latest arrival."""
        longest = sum(self.times_of_flight) + sum(margin[1] for margin in self.time_margins)
        return to_jd(self.window_start), to_jd(self.window_end) + longest

    @property
    def in_tables(self) -> bool:
        """Whether the planet tables of the package cover all dates of the mission."""
        first, last = self.date_span
        return FIRST_JD <= first and last <= LAST_JD

    def validate(self):
        """Raise ValueError or NotImplementedError for options that cannot work.

        Switches best leg tracking off for a single leg. If it is on, moves MBH behind the
        first other island, because it needs the legs that others have found.
        """
        if isinstance(self.bodies, str) or len(self.bodies) < 2:
            raise ValueError(f"bodies must name at least a departure and an arrival, not {self.bodies!r}")
        for body in self.bodies:
            check_choice("body", body, tuple(BODIES))
        if not self.legs == len(self.times_of_flight) == len(self.time_margins):
            raise ValueError(
                f"{len(self.bodies)} bodies need {self.legs} times of flight and margins, "
                f"not {len(self.times_of_flight)} and {len(self.time_margins)}"
            )
        for days, margins in zip(self.times_of_flight, self.time_margins, strict=True):
            check_number("a time of flight", days, above=0)
            if len(margins) != 2:
                raise ValueError(f"every time margin needs the days less and more, not {margins!r}")
            for margin in margins:
                check_number("a time margin", margin, 0)
        if any(days <= less for days, (less, _) in zip(self.times_of_flight, self.time_margins, strict=True)):
            raise ValueError("every time of flight must be longer than its lower margin")
        check_choice("solver", self.solver, (INDIRECT, DIRECT, LT_INDIRECT, LT_DIRECT))
        if self.solver in FORWARD_ONLY and self.legs != 1:
            raise ValueError(f"{self.solver} cannot fly by planets: use two bodies, or {INDIRECT} or {DIRECT}")
        check_choice("ephemeris", self.ephemeris, ("auto", "JPL_Horizons", "jplEphem"))
        if (self.ephemeris == "jplEphem") != (self.ephemeris_file is not None):
            raise ValueError("ephemeris_file must be given for the ephemeris 'jplEphem', and only for that one")
        if self.ephemeris_file is not None and not Path(self.ephemeris_file).is_file():
            raise ValueError(f"there is no ephemeris file {self.ephemeris_file}")
        for name in ("both_flyby_sides", "constraint_pruning", "cluster_pruning", "best_leg_tracking", "parallel"):
            if not isinstance(getattr(self, name), bool):
                raise ValueError(f"{name} must be True or False, not {getattr(self, name)!r}")
        if self.workers != -1:
            check_whole("workers", self.workers, 1)  # or -1
        for options in (
            self.thrust,
            self.cost,
            self.islands,
            self.ga,
            self.de,
            self.pso,
            self.mbh,
            self.lm,
            self.surrogate,
            self.generative,
            self.propellant,
        ):
            if options is not None:
                options.validate()
        for name in self.islands.algorithms:
            if getattr(self, name.lower()) is None:
                raise ValueError(f"there is a {name} island, but the mission has no options for {name}")
        if self.solver not in FORWARD_ONLY:
            self.thrust.validate_for_flybys()
        if self.solver == DIRECT and self.thrust.segments % 2:
            raise ValueError(f"the solver {DIRECT} needs an even number of segments")
        if self.solver not in SEGMENTED and self.thrust.method == "variable":
            raise ValueError("the indirect solvers do not support variable thrust")
        check_choice("goal", self.goal, ("cost", "propellant"))
        if self.goal == "propellant":
            self._check_propellant_can_change()
        if "MBH" in self.islands.algorithms:
            self._check_mbh_percentages()
        self._check_dates()
        if self.legs == 1:
            self.best_leg_tracking = False
        if self.best_leg_tracking:
            self._move_mbh_back()

    def _check_propellant_can_change(self):
        thrust = self.thrust
        if not (thrust.full_thrust > 0 and thrust.full_mass_flow > 0):
            raise ValueError("the goal 'propellant' needs an engine with a thrust and a mass flow above zero")
        runs_evenly = self.solver not in SEGMENTED or (
            thrust.method == "variable" and min(thrust.thrust) > 0 and thrust.mass_flow_method == "constant"
        )
        by_sun = thrust.method == "equation" and thrust.mass_flow_method == "equation"
        if runs_evenly and not by_sun and not any(less or more for less, more in self.time_margins):
            raise ValueError(
                "the goal 'propellant' cannot work here: the engine never stops and always burns the same, and the "
                "flight times are fixed. Give them margins, or use a direct solver with an engine that can stop"
            )

    def _move_mbh_back(self):
        """Put MBH islands at the front behind the others, together with their options."""
        islands = self.islands
        others = [i for i, name in enumerate(islands.algorithms) if name != "MBH"]
        if not others or others[0] == 0:
            return
        order = [*range(others[0], len(islands.algorithms)), *range(others[0])]
        methods = islands.selection_method, islands.replacement_method
        selection, replacement = (m if isinstance(m, str) else tuple(m[i] for i in order) for m in methods)
        self.islands = replace(
            islands,
            algorithms=[islands.algorithms[i] for i in order],
            share=tuple(islands.share[i] for i in order),
            receive=tuple(islands.receive[i] for i in order),
            connections=tuple(tuple(islands.connections[i][j] for j in order) for i in order),
            selection_method=selection,
            replacement_method=replacement,
        )

    def _check_mbh_percentages(self):
        rounds = self.islands.migrations + 1
        counts = len(self.mbh.feasibility_percent), len(self.mbh.perturbation_percent)
        if min(counts) < rounds:
            raise ValueError(
                f"MBH needs {rounds} feasibility and perturbation percentages "
                f"(one more than the migrations), not {counts[0]} and {counts[1]}"
            )
        if max(counts) > rounds:
            log.warning("MBH only uses the first %d of its feasibility and perturbation percentages.", rounds)

    def _check_dates(self):
        for name in ("window_start", "window_end"):
            if not isinstance(getattr(self, name), datetime):
                raise ValueError(f"{name} must be a datetime, not {getattr(self, name)!r}")
        if self.window_end < self.window_start:
            raise ValueError("the launch window ends before it starts")
        if self.ephemeris == "jplEphem":
            return  # the file has its own limits
        first, last = self.date_span
        if self.ephemeris == "auto":
            if first < to_jd(datetime(FIRST_YEAR, 1, 1)) or last >= to_jd(datetime(LAST_YEAR + 1, 1, 1)):
                raise ValueError(
                    f"there is planet data for {FIRST_YEAR} to {LAST_YEAR}. For other years, name a file of JPL with "
                    "ephemeris='jplEphem' and ephemeris_file"
                )
        elif first < FIRST_JD:
            raise ValueError("the tables 'JPL_Horizons' begin on 1 Jan 1970. For earlier launches use ephemeris='auto'")
        elif last > LAST_JD:
            raise ValueError("the tables 'JPL_Horizons' end on 31 Dec 2030. For later arrivals use ephemeris='auto'")
