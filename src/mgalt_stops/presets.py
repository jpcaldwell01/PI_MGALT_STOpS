"""Tested option sets. Copy one and change it with ``dataclasses.replace``.

The sets come from version 1.3, except for LM, SURROGATE, GENERATIVE, 'Rauwolf-solar' and 'Yam-GALLOP-throttled'. A few
of their values are not those that the thesis prints:

- MBH '10000_800' has wider tolerances and changes than Table 7.5: there they are 20, 5, 2.25, 1.00 and 0.09, 0.06,
  0.03, 0.01.
- 'Yam-GALLOP' leaves without the 0.2 km/s from the launch vehicle that section 7.1 gives for the test case.
"""

from dataclasses import replace

from mgalt_stops.options import (
    CostOptions,
    DEOptions,
    GAOptions,
    GenerativeOptions,
    IslandOptions,
    LMOptions,
    MBHOptions,
    PSOOptions,
    SurrogateOptions,
    ThrustOptions,
)

# Named after the publications they come from. STOUR and GALLOP are the tools used by Yam.
_YAM = ThrustOptions(mass=20000, thrust=2.26, mass_flow=3.84e-5, isp=6000, engines=5, launch_dv_tangential=0.2)
# The source of these values is unknown, and they do not agree with each other. The solar formula of
# 'Rauwolf-solar' gives 3.3787 N at 1 AU, not 3.787 N: maybe a digit was lost. For 3.3787 N the mass flow
# thrust / (g0 * isp) is 1.148e-4 kg/s, not 6.787e-5 kg/s, which belongs to 2 N.
_RAUWOLF = ThrustOptions(mass=4545.5, thrust=3.787, mass_flow=6.787e-5, isp=3000, segments=10, engines=1)
THRUST = {
    "Custom-1": ThrustOptions(mass=24235, thrust=2.26, mass_flow=20e-6, isp=4500, segments=10, engines=5),
    "Rauwolf": _RAUWOLF,
    "Rauwolf-solar": replace(_RAUWOLF, method="equation", mass_flow_method="equation", thrust=None, mass_flow=None),
    "Yam-STOUR": _YAM,
    "Yam-GALLOP": replace(_YAM, method="variable", thrust=(0, 2.26), launch_dv_tangential=0),
    # The same engines, but less thrust also takes less propellant, at the same isp. Yam-GALLOP burns the full mass flow
    # at any thrust above zero. At full thrust the equation gives 3.84e-5 kg/s too
    "Yam-GALLOP-throttled": replace(
        _YAM, method="variable", thrust=(0, 2.26), launch_dv_tangential=0, mass_flow_method="equation", mass_flow=None
    ),
}

# For the solvers whose names begin like this
COST = {
    "MGALT": CostOptions(),
    "LT": CostOptions(
        radius_tolerance=0.01,
        angle_tolerance=0.1,
        radial_velocity_tolerance=0.01,
        tangential_velocity_tolerance=0.01,
        time_weight=1,
    ),
}

# Migrations, with the four algorithms of the thesis: DE, GA, PSO and MBH. It uses 3M-all with the direct solver, and
# 4M-all with the indirect one
ISLANDS = {
    "2M-all": IslandOptions(2),
    "3M-all": IslandOptions(3),
    "4M-all": IslandOptions(4),
    "5M-all": IslandOptions(5, share=10, receive=10),
}

# Population, generations
GA = {
    "75_30": GAOptions(75, 30, tournament_size=10),
    "100_30": GAOptions(100, 30, tournament_size=3, mutation_probability=0.005, cross_points=20),
    "300_115": GAOptions(300, 115, tournament_size=10),
    "350_75": GAOptions(350, 75, tournament_size=25, mutation_probability=0.005, cross_points=20),
    "450_180": GAOptions(450, 180, tournament_size=15, mutation_probability=0.005),
}
DE = {
    "75_30": DEOptions(75, 30, tournament_size=3),
    "100_30": DEOptions(100, 30, tournament_size=2),
    "300_115": DEOptions(300, 115, tournament_size=3),
    "350_75": DEOptions(350, 75, tournament_size=2),
    "450_180": DEOptions(450, 180, tournament_size=3),
}

# Population, time steps
PSO = {
    "50_50": PSOOptions(50, 50, informants=5),
    "50_75": PSOOptions(50, 75, informants=4),
    "250_100": PSOOptions(250, 100, informants=5),
    "350_100": PSOOptions(350, 100, informants=4),
    "350_150": PSOOptions(350, 150, informants=5),
}

# Members and tries of the global search. See ``MBHOptions`` for the other numbers
MBH = {
    "15000_1500": MBHOptions(15000, 1500, 200, 125, (75.0, 10.0, 2.2, 1.3, 1.0), (0.13, 0.09, 0.06, 0.03, 0.01)),
    "1450_75": MBHOptions(1450, 75, 175, 100, (75.0, 10.0, 2.2), (0.13, 0.09, 0.06)),
    "2000_350": MBHOptions(2000, 350, 100, 25, (5.0, 2.5, 1.75, 1.25, 1.0), (0.10, 0.07, 0.05, 0.02, 0.01)),
    "750_300": MBHOptions(750, 300, 175, 100, (75.0, 10.0, 2.2), (0.13, 0.09, 0.06)),
    "10000_800": MBHOptions(10000, 800, 175, 100, (75.0, 10.0, 2.2, 1.3), (0.13, 0.09, 0.06, 0.03)),
}

# Searches, steps. SURROGATE and GENERATIVE make searches like those of LM that start from better places, see
# examples/learning_islands.py
LM = {
    "20_40": LMOptions(20, 40),
    "40_200": LMOptions(40, 200),
}
SURROGATE = {
    "20_40": SurrogateOptions(20, 40),
    "40_200": SurrogateOptions(40, 200),
}
GENERATIVE = {
    "20_40": GenerativeOptions(20, 40),
    "40_200": GenerativeOptions(40, 200),
}
