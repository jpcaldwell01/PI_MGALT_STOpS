"""Forward shooting of a single leg without flybys.

The leg is integrated from the departure planet to the arrival date. The cost is the distance from
the arrival planet, or from its orbit if the angle has no weight. From LT_IN_FSM_2D.m and
LT_DIR_FSM_2D.m, which had no result for a failed integration and compared 359 and 1 deg as 358 deg.
"""

import numpy as np

from mgalt_stops.ephemeris.state import body_state
from mgalt_stops.numerics.compiled import compiled, generic
from mgalt_stops.solvers.conditions import orbit_state, polar_state
from mgalt_stops.solvers.cost import match_cost
from mgalt_stops.solvers.setup import TU
from mgalt_stops.solvers.shooting import BACKWARD_END, BACKWARD_START, FORWARD_END, FORWARD_START, launch_conditions


@generic
def shoot_forward(fly, setup, member, states, leg_costs):
    """Evaluate one member. Returns False if it cannot be integrated.

    ``fly(setup, member, start, duration)`` integrates the leg and returns whether that succeeded
    and the state at the end. In ``states`` the target stands where a backward arc would be.
    """
    if not np.isfinite(member).all():
        return False
    departure, days = member[setup.genes.departure[0]], member[setup.genes.time_of_flight[0]]
    flight_time = days * 86400 / TU
    radius, angle, v_rad, v_tan = launch_conditions(setup, departure)[2]
    states[0, FORWARD_START] = np.array([radius, angle, v_rad, v_tan, setup.mass])
    flown, end = fly(setup, member, states[0, FORWARD_START], flight_time)
    if not (flown and np.isfinite(end).all()):
        return False
    radius, angle, v_rad, v_tan = target_state(setup, departure, departure + days, end[1])
    states[0, FORWARD_END] = end
    states[0, BACKWARD_START] = states[0, BACKWARD_END] = np.array([radius, angle, v_rad, v_tan, end[4]])
    leg_costs[0] = match_cost(setup, 0, states[0, FORWARD_END], states[0, BACKWARD_END], flight_time)
    return True


@compiled
def target_state(setup, departure, arrival, angle):
    """Polar state to reach: that of the planet at the arrival, or of its orbit at ``angle`` [deg].

    From MGALT_conditionsFinal.m. As there, the orbit is the one the planet is on at the departure.
    """
    if setup.weights[1] != 0:
        position, velocity = body_state(setup.ephemeris, arrival, 1)
        return polar_state(position, velocity)
    position, velocity = body_state(setup.ephemeris, departure, 1)
    return orbit_state(position, velocity, angle)
