"""Define a mission and run it: Earth to Mars with small populations. Takes seconds, but the first run compiles."""

import logging
from datetime import datetime

from mgalt_stops.cli import report
from mgalt_stops.config import Mission
from mgalt_stops.optimizer import optimize
from mgalt_stops.options import DEOptions, GAOptions, IslandOptions, MBHOptions, PSOOptions
from mgalt_stops.presets import THRUST

MISSION = Mission(
    bodies=("Earth", "Mars"),
    window_start=datetime(2021, 10, 1),
    window_end=datetime(2022, 12, 1),
    times_of_flight=[752],  # days, one for each leg
    time_margins=[(100, 100)],  # days less and more
    thrust=THRUST["Yam-STOUR"],
    islands=IslandOptions(migrations=1),
    ga=GAOptions(population=40, generations=10, tournament_size=4),
    de=DEOptions(population=40, generations=10, tournament_size=3),
    pso=PSOOptions(population=40, steps=10, informants=4),
    mbh=MBHOptions(
        global_members=200,
        global_tries=20,
        local_members=20,
        local_tries=20,
        feasibility_percent=(75, 10),
        perturbation_percent=(0.13, 0.09),
    ),
    best_leg_tracking=False,  # of no use with a single leg
)

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    report(optimize(MISSION, seed=1))
