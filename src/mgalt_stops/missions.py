"""The missions that come with the package. Use them as examples for your own."""

import copy
from dataclasses import replace
from datetime import datetime

from mgalt_stops.config import Mission
from mgalt_stops.options import DEOptions, GAOptions, IslandOptions, MBHOptions, PSOOptions
from mgalt_stops.presets import DE, GA, ISLANDS, MBH, PSO, THRUST
from mgalt_stops.solvers.setup import DIRECT, INDIRECT

_EARTH_MARS = Mission(
    bodies=("Earth", "Mars"),
    window_start=datetime(2021, 10, 1),
    window_end=datetime(2022, 12, 1),
    times_of_flight=[752],
    time_margins=[(100, 100)],
    solver=INDIRECT,
    thrust=THRUST["Yam-STOUR"],
    islands=ISLANDS["2M-all"],
    ga=GA["75_30"],
    de=DE["75_30"],
    pso=PSO["50_50"],
    mbh=MBH["1450_75"],
    parallel=False,
    cluster_pruning=False,
    best_leg_tracking=False,
)

# Earth to Jupiter with a flyby of Mars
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
    islands=ISLANDS["4M-all"],
    ga=GA["450_180"],
    de=DE["450_180"],
    pso=PSO["350_150"],
    mbh=MBH["15000_1500"],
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

MISSIONS = {
    # Checks an installation in under a minute. Its results are poor.
    "tiny": replace(
        _T2_INDIRECT_SHORT,
        islands=IslandOptions(1, share=3, receive=3),
        ga=GAOptions(10, 3, tournament_size=3),
        de=DEOptions(10, 3, tournament_size=3),
        pso=PSOOptions(10, 3, informants=3),
        mbh=MBHOptions(20, 3, 3, 3, (75, 10), (0.13, 0.09)),
    ),
    # A small test that does not always give good results: 25 minutes on a Raspberry Pi 5
    "demo_short": _T2_INDIRECT_SHORT,
    "demo_long": _T2_INDIRECT_LONG,
    "custom": replace(_EARTH_MARS, best_leg_tracking=True),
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
        islands=ISLANDS["3M-all"],
        ga=GA["300_115"],
        de=DE["300_115"],
        pso=PSO["250_100"],
        mbh=MBH["10000_800"],
    ),
}


def get_mission(name: str) -> Mission:
    """A copy of a mission, free to change."""
    if name not in MISSIONS:
        raise ValueError(f"there is no mission {name!r}; choose from {', '.join(MISSIONS)}")
    return copy.deepcopy(MISSIONS[name])
