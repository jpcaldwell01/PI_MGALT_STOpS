"""Planet positions and velocities from JPL Horizons, stored for 1970 to 2030.

tools/convert_planet_data.py makes the files from the yearly ones of the MATLAB version.

The vectors of Horizons start at the barycentre of the solar system, but the solvers put the Sun in the centre.
The Sun moves up to 1.46 million km (0.01 DU) and 16 m/s relative to the barycentre. Its own table comes from
the ephemeris file DE432s of JPL (tools/make_sun_table.py) and is subtracted when the planets are loaded.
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
    positions: np.ndarray  # (3 * bodies, samples) [km]
    velocities: np.ndarray  # (3 * bodies, samples) [km/s]


def calendar_years(start: float, end: float) -> tuple[float, float]:
    """Julian dates from 1 January of the year of ``start`` to that after the year of ``end``."""
    return to_jd(datetime(from_jd(start).year, 1, 1)), to_jd(datetime(from_jd(end).year + 1, 1, 1))


def _load_table(body):
    """All samples of one body, from the barycentre."""
    with np.load(DATA / f"{body}.npz") as table:
        return Ephemeris(table["jd"], table["positions"], table["velocities"])


def load_ephemeris(bodies: Sequence[str], start: float, end: float) -> Ephemeris:
    """Heliocentric samples of all bodies for the calendar years from ``start`` to ``end`` (Julian dates)."""
    first, last = calendar_years(start, end)
    if first < FIRST_JD or last > LAST_JD + 1:
        raise ValueError(f"no planet data for {from_jd(start).year} to {from_jd(end).year}")
    sun = _load_table("Sun")
    jd = sun.jd  # the same in all tables
    samples = (first <= jd) & (jd < last)
    tables = [_load_table(body) for body in bodies]
    # Column by column in memory, because every lookup reads one sample
    return Ephemeris(
        jd[samples],
        np.asfortranarray(np.vstack([(table.positions - sun.positions)[:, samples] for table in tables])),
        np.asfortranarray(np.vstack([(table.velocities - sun.velocities)[:, samples] for table in tables])),
    )
