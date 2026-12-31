"""Planet states at any date."""

import numpy as np
from scipy.integrate import odeint

from mgalt_stops.ephemeris.constants import SECONDS_PER_DAY, SUN_MU
from mgalt_stops.ephemeris.tables import Ephemeris
from mgalt_stops.ephemeris.two_body import two_body_rates


def body_state(ephemeris: Ephemeris, jd: float, body: int) -> tuple[np.ndarray, np.ndarray]:
    """Heliocentric position [km] and velocity [km/s] of body number ``body`` at a Julian date.

    Propagates from the nearest sample, in whole seconds.
    """
    nearest = np.argmin(np.abs(ephemeris.jd - jd))
    seconds = round((jd - ephemeris.jd[nearest]) * SECONDS_PER_DAY)
    times = np.arange(0, seconds + 1) if seconds > 0 else np.arange(0, seconds - 1, -1)
    rows = slice(3 * body, 3 * body + 3)
    start = np.concatenate((ephemeris.positions[rows, nearest], ephemeris.velocities[rows, nearest]))
    end = odeint(two_body_rates, start, times, args=(SUN_MU,), rtol=1e-8)[-1]
    return end[:3], end[3:]
