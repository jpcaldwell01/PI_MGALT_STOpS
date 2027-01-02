"""The missions that come with the package. Use them as examples for your own."""

import copy
import runpy
from dataclasses import replace
from datetime import datetime
from pathlib import Path

from mgalt_stops.config import Mission
from mgalt_stops.options import DEOptions, GAOptions, IslandOptions, LMOptions, MBHOptions, PSOOptions
from mgalt_stops.presets import COST, DE, GA, LM, MBH, PSO, THRUST
from mgalt_stops.solvers.setup import DIRECT, INDIRECT, LT_DIRECT, LT_INDIRECT

# LM takes the place that MBH has in the thesis. It also hops between basins, but follows the derivatives of the gaps,
# and closes trajectories that MBH does not. The options of MBH are still here: for the algorithms of the thesis, use
# islands=ISLANDS["2M-all"] from the presets.
_ALGORITHMS = ["DE", "GA", "PSO", "LM"]

_EARTH_MARS = Mission(
    bodies=("Earth", "Mars"),
    window_start=datetime(2021, 10, 1),
    window_end=datetime(2022, 12, 1),
    times_of_flight=[752],
    time_margins=[(100, 100)],
    solver=INDIRECT,
    thrust=THRUST["Yam-STOUR"],
    islands=IslandOptions(2, _ALGORITHMS),
    ga=GA["75_30"],
    de=DE["75_30"],
    pso=PSO["50_50"],
    mbh=MBH["1450_75"],
    lm=LM["20_40"],
    parallel=False,
    cluster_pruning=False,
    best_leg_tracking=False,
)

# Earth to Jupiter with a flyby of Mars: Test Case 2 of the thesis, section 7.1, in short and long runs. The launch
# windows are those of the thesis or a few weeks wider
_T2_INDIRECT_SHORT = replace(
    _EARTH_MARS,
    bodies=("Earth", "Mars", "Jupiter"),
    window_start=datetime(2020, 11, 1),
    window_end=datetime(2022, 12, 1),
    times_of_flight=[752, 1448],
    time_margins=[(100, 100), (300, 300)],
    parallel=True,
    cluster_pruning=True,
    best_leg_tracking=True,
)
_T2_INDIRECT_LONG = replace(
    _T2_INDIRECT_SHORT,
    islands=IslandOptions(4, _ALGORITHMS),
    ga=GA["450_180"],
    de=DE["450_180"],
    pso=PSO["350_150"],
    mbh=MBH["15000_1500"],
    lm=LM["40_200"],
)
_T2_DIRECT_SHORT = replace(
    _T2_INDIRECT_SHORT,
    window_start=datetime(2021, 9, 16),
    window_end=datetime(2022, 1, 16),
    times_of_flight=[855, 1346],
    time_margins=[(50, 50), (50, 50)],
    solver=DIRECT,
    thrust=THRUST["Yam-GALLOP"],
    mbh=MBH["750_300"],
    constraint_pruning=True,
)
# Earth to Mars with forward shooting. The cost has wider tolerances, and the flight time counts too
_LT_INDIRECT = replace(_EARTH_MARS, times_of_flight=[600], solver=LT_INDIRECT, cost=COST["LT"], parallel=True)
_LT_DIRECT = replace(
    _LT_INDIRECT,
    times_of_flight=[350],
    solver=LT_DIRECT,
    thrust=THRUST["Rauwolf"],
    ga=GA["100_30"],
    de=DE["100_30"],
    pso=PSO["50_75"],
)
_LT_SOLAR = replace(_LT_DIRECT, times_of_flight=[400], thrust=THRUST["Rauwolf-solar"])

MISSIONS = {
    # Checks an installation. Its populations are far too small to find a good trajectory
    "tiny": replace(
        _T2_INDIRECT_SHORT,
        islands=IslandOptions(1, _ALGORITHMS, share=3, receive=3),
        ga=GAOptions(10, 3, tournament_size=3),
        de=DEOptions(10, 3, tournament_size=3),
        pso=PSOOptions(10, 3, informants=3),
        mbh=MBHOptions(20, 3, 3, 3, (75, 10), (0.13, 0.09)),
        lm=LMOptions(3, 3, 3),
    ),
    # A first example that takes seconds. Its arcs met within the tolerances in 28 of 30 runs with different seeds
    "demo_short": _T2_INDIRECT_SHORT,
    "demo_long": _T2_INDIRECT_LONG,
    "custom": _EARTH_MARS,
    # Five legs. The engine is too weak for a spacecraft of 20,000 kg in these flight times, so this does not close. It
    # does with 6,000 kg, or with more time on every leg, about twice as much in total
    "EVMVEJ_IN": replace(
        _T2_INDIRECT_LONG,
        bodies=("Earth", "Venus", "Mars", "Venus", "Earth", "Jupiter"),
        window_start=datetime(2021, 9, 24),
        window_end=datetime(2021, 11, 24),
        times_of_flight=[150, 128, 330, 58, 770],
        time_margins=[(50, 50), (50, 50), (50, 50), (15, 50), (50, 50)],
    ),
    "MGALT_STOpS_T2_IN_SHORT": replace(_T2_INDIRECT_SHORT, parallel=False, constraint_pruning=True),
    "MGALT_STOpS_T2_IN_LONG": _T2_INDIRECT_LONG,
    "MGALT_STOpS_T2_DIR_SHORT": _T2_DIRECT_SHORT,
    "MGALT_STOpS_T2_DIR_LONG": replace(
        _T2_DIRECT_SHORT,
        window_start=datetime(2021, 8, 1),
        window_end=datetime(2022, 3, 1),
        islands=IslandOptions(3, _ALGORITHMS),
        ga=GA["300_115"],
        de=DE["300_115"],
        pso=PSO["250_100"],
        mbh=MBH["10000_800"],
        lm=LM["40_200"],
    ),
    # The best flight ends at the longest time allowed, 700 days. Its gaps cost 0.96, so it just closes, but with the
    # part for the flight time the cost stays at 1.21. With up to 750 days it takes 724, and the cost is 0.38
    "LT_STOpS_IN_SHORT": _LT_INDIRECT,
    "LT_STOpS_DIR_SHORT": _LT_DIRECT,
    "LT_STOpS_DIR_SOLAR": _LT_SOLAR,
}


def get_mission(name: str) -> Mission:
    """A copy of a mission, free to change."""
    if name not in MISSIONS:
        raise ValueError(f"there is no mission {name!r}; choose from {', '.join(MISSIONS)}")
    return copy.deepcopy(MISSIONS[name])


def load_mission(file: str | Path) -> Mission:
    """The mission that a Python file makes, like the one that ``mgalt-stops new`` writes.

    Runs the file. Raises ValueError if it does not make exactly one mission, or none with the name ``mission``.
    """
    names = runpy.run_path(str(file), run_name="mission_file")  # not "__main__", so that it does not start a run itself
    found = {name: value for name, value in names.items() if isinstance(value, Mission)}
    for name in ("mission", "MISSION"):
        if name in found:
            return copy.deepcopy(found[name])
    if len(found) != 1:
        many = f"it has several missions ({', '.join(found)})" if found else "it has no mission"
        raise ValueError(f"{many}. Call the one to run 'mission'")
    return copy.deepcopy(*found.values())
