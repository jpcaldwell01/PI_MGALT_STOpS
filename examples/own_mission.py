"""Define a mission and run it: Earth to Mars with small populations. Takes seconds, but the first run compiles.

The search is so small that it does not always succeed. Of the seeds 1 to 20, 17 find a closed trajectory, and seed 1
is not one of them. Try another seed, or more generations and steps.
"""

import logging
from datetime import datetime

from mgalt_stops.cli import report
from mgalt_stops.config import Mission
from mgalt_stops.optimizer import optimize
from mgalt_stops.options import DEOptions, GAOptions, IslandOptions, LMOptions, PSOOptions
from mgalt_stops.presets import THRUST

MISSION = Mission(
    bodies=("Earth", "Mars"),
    window_start=datetime(2021, 10, 1),
    window_end=datetime(2022, 12, 1),
    times_of_flight=[752],  # days, one for each leg
    time_margins=[(100, 100)],  # days less and more
    thrust=THRUST["Yam-STOUR"],
    islands=IslandOptions(migrations=1, algorithms=["DE", "GA", "PSO", "LM"]),
    ga=GAOptions(population=40, generations=10, tournament_size=4),
    de=DEOptions(population=40, generations=10, tournament_size=3),
    pso=PSOOptions(population=40, steps=10, informants=4),
    lm=LMOptions(searches=10, steps=30),
    best_leg_tracking=False,  # of no use with a single leg
)

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    report(optimize(MISSION, seed=1))
