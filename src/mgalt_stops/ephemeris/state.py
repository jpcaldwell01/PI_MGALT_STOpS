"""Planet states at any date."""

import numpy as np

from mgalt_stops.ephemeris.constants import SECONDS_PER_DAY
from mgalt_stops.ephemeris.two_body import propagate
from mgalt_stops.numerics.compiled import compiled


@compiled
def nearest_sample(dates, jd):
    """Index of the date closest to a Julian date, the earlier one if two are equally close."""
    after = min(max(np.searchsorted(dates, jd), 1), len(dates) - 1)
    return after - 1 if jd - dates[after - 1] <= dates[after] - jd else after


@compiled
def body_state(ephemeris, jd, body):
    """Heliocentric position [km] and velocity [km/s] of body number ``body`` at a Julian date.

    Propagates from the nearest sample, in whole seconds.
    """
    nearest = nearest_sample(ephemeris.jd, jd)
    seconds = round((jd - ephemeris.jd[nearest]) * SECONDS_PER_DAY)
    start = np.empty(6)
    start[:3] = ephemeris.positions[3 * body : 3 * body + 3, nearest]
    start[3:] = ephemeris.velocities[3 * body : 3 * body + 3, nearest]
    end = propagate(start, float(seconds))
    return end[:3], end[3:]
