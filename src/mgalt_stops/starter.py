"""Your mission. Change the values below, then start the search:

    mgalt-stops run THIS_FILE

It looks for a flight that is possible at all. Add --goal propellant to also look for one that burns little, --seed 1 to
repeat a run exactly, and --save-plots plots to save the plots. 'mgalt-stops run --help' shows more.
All options are in docs/options.md of https://github.com/jpcaldwell01/PI_MGALT_STOpS.
"""

from datetime import datetime

from mgalt_stops.config import Mission
from mgalt_stops.options import IslandOptions, ThrustOptions
from mgalt_stops.presets import DE, GA, LM, PSO
from mgalt_stops.solvers.setup import DIRECT

mission = Mission(
    # Departure, flybys and arrival: Mercury, Venus, Earth, Mars, Jupiter, Saturn, Uranus, Neptune or Pluto
    bodies=("Earth", "Mars"),
    # Earliest and latest launch
    window_start=datetime(2028, 3, 1),
    window_end=datetime(2028, 12, 1),
    # Days of flight from each planet to the next, and how many days less and more are allowed. With a flyby of Mars on
    # the way to Jupiter: times_of_flight=[700, 1400] and time_margins=[(200, 200), (300, 300)]
    times_of_flight=[500],
    time_margins=[(100, 100)],
    thrust=ThrustOptions(
        mass=3000,  # of the spacecraft at launch, with propellant [kg]
        method="variable",  # the engine can be throttled between these two:
        thrust=(0, 0.4),  # lowest and highest [N], all engines together
        isp=3000,  # specific impulse [s]. Higher burns less propellant
        mass_flow_method="equation",  # the propellant follows from the thrust and isp
        mass_flow=None,
    ),
    solver=DIRECT,  # the engine can change in each of 30 segments of a leg
    # The search. More migrations, and larger sets of the presets such as LM["40_200"], search longer
    islands=IslandOptions(migrations=2, algorithms=["DE", "GA", "PSO", "LM"]),
    de=DE["75_30"],
    ga=GA["75_30"],
    pso=PSO["50_50"],
    lm=LM["20_40"],
)
