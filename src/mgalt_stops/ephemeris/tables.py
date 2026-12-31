"""Planet positions and velocities from JPL Horizons, stored for 1970 to 2030.

tools/convert_planet_data.py makes the files from the yearly ones of the MATLAB version.
"""

from collections.abc import Sequence
from datetime import datetime
from pathlib import Path
from typing import NamedTuple

import numpy as np

from mgalt_stops.ephemeris.dates import from_jd, to_jd

DATA = Path(__file__).with_name("data")
FIRST_JD = 2440587.5  # 1 Jan 1970
LAST_JD = 2462867.25  # last sample, 31 Dec 2030


class Ephemeris(NamedTuple):
    """Samples every 6 hours. Rows 3*i to 3*i+2 of the vectors belong to body i of the mission."""

    jd: np.ndarray  # (samples,) Julian dates
    positions: np.ndarray  # (3 * bodies, samples) heliocentric [km]
    velocities: np.ndarray  # (3 * bodies, samples) heliocentric [km/s]


def load_ephemeris(bodies: Sequence[str], start: float, end: float) -> Ephemeris:
    """Samples of all bodies for the calendar years from ``start`` to ``end`` (Julian dates)."""
    first_year, last_year = from_jd(start).year, from_jd(end).year
    if first_year < from_jd(FIRST_JD).year or last_year > from_jd(LAST_JD).year:
        raise ValueError(f"no planet data for {first_year} to {last_year}")
    first, last = to_jd(datetime(first_year, 1, 1)), to_jd(datetime(last_year + 1, 1, 1))
    tables = []
    for body in bodies:
        with np.load(DATA / f"{body}.npz") as table:
            tables.append({name: table[name] for name in ("jd", "positions", "velocities")})
    jd = tables[0]["jd"]  # the same for all planets
    samples = (first <= jd) & (jd < last)
    # Column by column in memory, because every lookup reads one sample
    return Ephemeris(
        jd[samples],
        np.asfortranarray(np.vstack([table["positions"][:, samples] for table in tables])),
        np.asfortranarray(np.vstack([table["velocities"][:, samples] for table in tables])),
    )
