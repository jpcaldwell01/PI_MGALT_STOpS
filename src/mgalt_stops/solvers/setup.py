"""Everything the trajectory solvers need, as plain numbers and arrays that compiled code can read."""

from typing import NamedTuple

import numpy as np

from mgalt_stops.ephemeris.constants import AU, SECONDS_PER_DAY, SUN_MU, TU_DAYS
from mgalt_stops.ephemeris.tables import Ephemeris
from mgalt_stops.numerics.compiled import compiled
from mgalt_stops.solvers.layout import GeneTable

# Forward-backward shooting over any number of legs
INDIRECT = "MGALT_IN_FBSM_2D"  # costates steer a constant thrust
DIRECT = "MGALT_DIR_FBSM_2D"  # thrust and angle are constant in each segment
# Forward shooting of a single leg, without flybys
LT_INDIRECT = "LT_IN_FSM_2D"
LT_DIRECT = "LT_DIR_FSM_2D"

SEGMENTED = (DIRECT, LT_DIRECT)
FORWARD_ONLY = (LT_INDIRECT, LT_DIRECT)

TU = TU_DAYS * SECONDS_PER_DAY  # time unit [s]
MU = SUN_MU * (TU**2 / AU**3)  # Sun [DU^3/TU^2]


class SolverSetup(NamedTuple):
    """A mission as the solvers see it. ``problem.solver_setup`` makes it.

    Numba compiles again for every new combination of types, so keep the types given here.
    """

    legs: int
    genes: GeneTable
    ephemeris: Ephemeris
    # Flyby data of every body of the mission
    body_mu: np.ndarray  # [km^3/s^2]
    min_flyby_radius: np.ndarray  # [km]
    soi_radius: np.ndarray  # [km]
    # Spacecraft
    segments: int  # per leg, direct solvers only
    mass: float  # at launch [kg]
    thrust: float  # largest thrust [N], at 1 DU if it depends on solar power
    variable_thrust: bool  # direct solvers: genes hold a thrust [N] instead of an on/off switch
    mass_flow: float  # [kg/s], that of the largest thrust if it follows the thrust
    flow_follows_thrust: bool
    solar_power: bool  # thrust depends on the distance from the Sun, see ``solvers.engine``
    duty_cycle: float  # nan: calculated from the segments that thrust
    launch_dv: np.ndarray  # (2,) radial, tangential [km/s]
    # Cost
    tolerances: np.ndarray  # (4,) radius [DU], angle [deg], radial and tangential velocity [DU/TU]
    weights: np.ndarray  # (4,) of the four errors
    time_weight: float
    time_tolerance: float  # [TU]
    times_of_flight: np.ndarray  # wanted for each leg [days]
    control_step: float  # step for shrinking flyby controls to the unit circle


@compiled
def force(newton):
    """Thrust in kg*DU/TU^2."""
    return newton / 1000 * TU**2 / AU
