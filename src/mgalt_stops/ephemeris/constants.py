"""Units and physical constants of the Sun and the planets."""
from typing import NamedTuple

SECONDS_PER_DAY = 86400
AU = 1.496e8        # distance unit DU [km]
TU_DAYS = 58.13     # time unit TU [days]

SUN_MU = 132712440018       # [km^3/s^2]
SUN_RADIUS = 695800         # [km]


class Body(NamedTuple):
    radius: float               # [km]
    mu: float                   # gravitational parameter [km^3/s^2]
    min_flyby_radius: float     # smallest allowed periapsis of a flyby, from the centre [km]
    soi_diameter: float         # sphere of influence [km]
    period: float               # orbital period [days]


BODIES = {
    "Mercury": Body(2440, 22032, 2740, 112000, 87.97),
    "Venus": Body(6052, 324859, 6351, 616000, 224.7),
    "Earth": Body(6378, 398600.4418, 6678, 925000, 365.26),
    "Mars": Body(3390, 42838.37, 3689, 577000, 686.98),
    "Jupiter": Body(69911, 126686534, 600000, 48200000, 4332.82),
    "Saturn": Body(58232, 37931187, 70000, 54800000, 10755.70),
    "Uranus": Body(25362, 5793939, 40000, 51800000, 30687.15),
    "Neptune": Body(24622, 6836529, 40000, 3080000, 60190.03),
    # The period is not Pluto's (about 90560 days). It is only used to draw the orbit.
    "Pluto": Body(1184, 871, 1500, 112000, 695800),
}
