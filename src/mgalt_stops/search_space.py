"""Limits of every variable of a member."""

from dataclasses import dataclass

import numpy as np

from mgalt_stops.config import Mission
from mgalt_stops.ephemeris.dates import to_jd
from mgalt_stops.ephemeris.tables import Ephemeris
from mgalt_stops.solvers.layout import GeneLayout
from mgalt_stops.solvers.setup import DIRECT, LT_INDIRECT, SEGMENTED

# Thrust angles that Thruster Angle Pruning allows on the way to an outer planet, from the local horizontal [deg]. From
# section 4.2 of the thesis, which found them with trajectories to Mars, Jupiter, Saturn and Mercury. It measures them
# from the velocity, which is nearly horizontal while the orbit is nearly a circle
PRUNED_ANGLES = (-45, 75)


@dataclass
class SearchSpace:
    """Limits of every variable, in the order of ``layout`` and with the units of its variables."""

    layout: GeneLayout
    low: np.ndarray  # (genes,)
    high: np.ndarray
    pruned_low: np.ndarray  # smaller limits, after cluster pruning
    pruned_high: np.ndarray
    switches: np.ndarray  # (genes,) True for variables that are 0 or 1

    @property
    def limits(self) -> tuple[np.ndarray, np.ndarray]:
        """Lower and upper limits with pruning."""
        return np.maximum(self.low, self.pruned_low), np.minimum(self.high, self.pruned_high)


def search_space(mission: Mission, ephemeris: Ephemeris) -> SearchSpace:
    """Limits from the launch window, the times of flight and the solver's steering variables."""
    direct = mission.solver in SEGMENTED
    if mission.solver == DIRECT and mission.thrust.segments % 2:
        raise ValueError(f"the solver {DIRECT} needs an even number of segments")

    costates = 3 if mission.solver == LT_INDIRECT else 6
    layout = GeneLayout(mission.legs, 2 * mission.thrust.segments if direct else costates, mission.both_flyby_sides)
    low, high = np.zeros(layout.size), np.zeros(layout.size)
    switches = np.zeros(layout.size, dtype=bool)
    on_or_off = direct and mission.thrust.method != "variable"
    earliest, latest = to_jd(mission.window_start), to_jd(mission.window_end)
    shortest = [days - margin[0] for days, margin in zip(mission.times_of_flight, mission.time_margins, strict=True)]
    longest = [days + margin[1] for days, margin in zip(mission.times_of_flight, mission.time_margins, strict=True)]

    for leg in range(mission.legs):
        departure, flight, steering = layout.departure(leg), layout.time_of_flight(leg), layout.steering_genes(leg)
        low[departure], high[departure] = earliest + sum(shortest[:leg]), latest + sum(longest[:leg])
        low[flight], high[flight] = shortest[leg], longest[leg]
        if direct:
            low[steering][0::2], high[steering][0::2] = (0, 1) if on_or_off else mission.thrust.thrust
            switches[steering][0::2] = on_or_off
            low[steering][1::2], high[steering][1::2] = _angles(mission, ephemeris, leg)
        else:
            low[steering], high[steering] = -1, 1
        if leg < mission.legs - 1:
            if layout.sides:
                low[layout.side(leg)], high[layout.side(leg)] = 0, 1
                switches[layout.side(leg)] = True
            low[layout.periapsis(leg)], high[layout.periapsis(leg)] = 0, 1
            low[layout.controls(leg)], high[layout.controls(leg)] = -1, 1
    if on_or_off:
        low[layout.steering_genes(0).start] = 1  # the engine is always on when the spacecraft leaves
    return SearchSpace(layout, low, high, low.copy(), high.copy(), switches)


def _angles(mission, ephemeris, leg):
    """Limits of the thrust angle. Pruning lets the engine only speed up on the way to an
    outer planet and only slow down on the way to an inner one."""
    if not mission.constraint_pruning:
        return 0, 360
    start, end = (np.linalg.norm(ephemeris.positions[3 * body : 3 * body + 3, 0]) for body in (leg, leg + 1))
    turn = 0 if start < end else 180
    return PRUNED_ANGLES[0] + turn, PRUNED_ANGLES[1] + turn
