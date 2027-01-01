"""Planet positions and velocities from an ephemeris file of JPL (.bsp).

From planet_location.py, where this was a draft. That one kept the equatorial axes of the file and took
the centre of mass of Earth and Moon for the Earth.
"""

from collections.abc import Sequence
from pathlib import Path

import numpy as np
from jplephem.spk import SPK

from mgalt_stops.ephemeris.constants import SECONDS_PER_DAY
from mgalt_stops.ephemeris.dates import from_jd
from mgalt_stops.ephemeris.tables import Ephemeris, calendar_years

STEP = 0.25  # between samples [days], as in the tables
OBLIQUITY = np.radians(84381.448 / 3600)  # of the ecliptic at J2000, as JPL Horizons uses it (IAU 1976)
SUN = ((0, 10),)
# (centre, target) of the pieces that lead from the barycentre of the solar system to a planet. From Mars
# on, it is the centre of mass of the planet and its moons: up to 320 km from the planet, 2130 km for Pluto.
PIECES = {
    "Mercury": ((0, 1), (1, 199)),
    "Venus": ((0, 2), (2, 299)),
    "Earth": ((0, 3), (3, 399)),
    "Mars": ((0, 4),),
    "Jupiter": ((0, 5),),
    "Saturn": ((0, 6),),
    "Uranus": ((0, 7),),
    "Neptune": ((0, 8),),
    "Pluto": ((0, 9),),
}


def sample_spk(file: str | Path, bodies: Sequence[str], start: float, end: float) -> Ephemeris:
    """Heliocentric samples of all bodies in ecliptic axes, for the calendar years from ``start`` to ``end``."""
    jd = np.arange(*calendar_years(start, end), STEP)
    with SPK.open(str(file)) as kernel:
        covered = [(kernel[pair].start_jd, kernel[pair].end_jd) for body in bodies for pair in PIECES[body]]
        first, last = max(first for first, _ in covered), min(last for _, last in covered)
        if jd[0] < first or jd[-1] > last:
            raise ValueError(
                f"{file} has no planet data for some of the years of the mission, {from_jd(start).year} to "
                f"{from_jd(end).year}: it covers {_decimal_year(first):.1f} to {_decimal_year(last):.1f}"
            )
        sun = barycentric_state(kernel, SUN, jd)
        states = [to_ecliptic(barycentric_state(kernel, PIECES[body], jd) - sun) for body in bodies]
    return Ephemeris(
        jd,
        np.asfortranarray(np.vstack([state[0] for state in states])),
        np.asfortranarray(np.vstack([state[1] for state in states])),
    )


def _decimal_year(jd):
    """Only for messages. Some files reach past the year 9999, where the dates of Python end."""
    return 2000 + (jd - 2451544.5) / 365.25


def barycentric_state(kernel, pieces, jd):
    """Position [km] and velocity [km/s] from the barycentre of the solar system, (2, 3, dates)."""
    states = [kernel[pair].compute_and_differentiate(jd) for pair in pieces]
    position, per_day = (sum(parts) for parts in zip(*states, strict=True))
    return np.array([position, per_day / SECONDS_PER_DAY])


def to_ecliptic(state):
    """The same with ecliptic axes at J2000, instead of the equatorial ones of the file."""
    cosine, sine = np.cos(OBLIQUITY), np.sin(OBLIQUITY)
    return np.array([[1, 0, 0], [0, cosine, sine], [0, -sine, cosine]]) @ state
