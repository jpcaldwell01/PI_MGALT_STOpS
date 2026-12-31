"""Planet positions and velocities from JPL Horizons, stored for 1970 to 2030."""
from collections.abc import Sequence
from pathlib import Path
from typing import NamedTuple

import numpy as np
import scipy.io

from mgalt_stops.ephemeris.dates import from_jd

DATA = Path(__file__).with_name("data")
FIRST_JD = 2440587.5        # 1 Jan 1970
LAST_JD = 2462867.25        # last sample, 31 Dec 2030


class Ephemeris(NamedTuple):
    """Samples every 6 hours. Rows 3*i to 3*i+2 of the vectors belong to body i of the mission."""
    jd: np.ndarray              # (samples,) Julian dates
    positions: np.ndarray       # (3 * bodies, samples) heliocentric [km]
    velocities: np.ndarray      # (3 * bodies, samples) heliocentric [km/s]


def load_ephemeris(bodies: Sequence[str], start: float, end: float) -> Ephemeris:
    """Samples of all bodies for the calendar years from ``start`` to ``end`` (Julian dates).

    Known issue: a span that ends in the year after ``start`` only loads the first year.
    """
    first, last = from_jd(start).year, from_jd(end).year
    years = range(first, last + 1) if last - first > 1 else [first]
    tables = [[_load(body, year) for body in bodies] for year in years]
    return Ephemeris(
        np.concatenate([of_year[0]["JD"].ravel() for of_year in tables]),
        np.hstack([np.vstack([t["R"] for t in of_year]) for of_year in tables]),
        np.hstack([np.vstack([t["V"] for t in of_year]) for of_year in tables]))


def _load(body, year):
    path = DATA / f"{body}_{year}.mat"
    if not path.exists():
        raise FileNotFoundError(f"no ephemeris for {body} in {year} ({path})")
    return scipy.io.loadmat(path, variable_names=["JD", "R", "V"])
