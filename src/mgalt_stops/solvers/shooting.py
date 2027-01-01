"""Forward-backward shooting over all legs, shared by the indirect and the direct solver. Section 2.2 of the thesis.

Each leg is integrated forward from its departure planet and backward from its arrival
planet to the match point in the middle. The cost is the gap between both arcs.

A solver is a pair of compiled functions that turn the genes of a leg into arcs:

``fly(setup, member, leg, is_forward, start, duration)``
    Integrates an arc from the state ``start`` over ``duration`` [TU], negative for the backward arc.
    Returns whether that succeeded and the state at the end.
``masses(setup, member, leg, start_mass, match_mass, half_time, excess)``
    Returns the arrival mass and the duty cycle for the velocity change before a flyby. ``excess`` is how
    much the mass at the end must be lower than it seems.

The arrival mass is what is left when the spacecraft reaches the planet at the end of the leg: the backward arc
starts with it, the velocity change before a flyby moves it, and the next leg departs with it.

If the mass flow depends on the distance from the Sun, only the backward arc shows how much it burns.
It is then flown again with another mass at the end, until both arcs have the same mass at the match point.
"""

import numpy as np

from mgalt_stops.ephemeris.constants import AU
from mgalt_stops.numerics.compiled import compiled, generic
from mgalt_stops.solvers.conditions import lvlh_frame, planet_conditions
from mgalt_stops.solvers.cost import match_cost
from mgalt_stops.solvers.engine import solar_parts
from mgalt_stops.solvers.flyby import arrival_conditions, gravity_assist
from mgalt_stops.solvers.setup import TU

FAILURE_COST = 9999999999999999
SAME_MASS = 1e-9  # largest difference at the match point, relative
MOST_FLIGHTS = 30  # of a backward arc. About 4 are enough unless it burns nearly everything

# Second index of the array ``states``
FORWARD_START, FORWARD_END, BACKWARD_START, BACKWARD_END = range(4)


@generic
def evaluate_rows(shoot_member, setup, members, states, leg_costs, solved):
    """Evaluate every row of ``members``. Limits their flyby controls to the unit circle in place.

    ``shoot_member`` is ``shoot``, or ``forward.shoot_forward``, with the functions of a solver.

    Fills in, for each member, ``states`` (legs, 4, 5) at both ends of both arcs, ``leg_costs`` (legs,)
    and ``solved``. A failed integration gives ``FAILURE_COST``, divided over the legs.
    """
    for i in range(len(members)):
        solved[i] = shoot_member(setup, members[i], states[i], leg_costs[i])
        if not solved[i]:
            states[i] = np.nan
            leg_costs[i] = FAILURE_COST / setup.legs


@compiled
def launch_conditions(setup, jd):
    """``planet_conditions`` of the departure planet, with the velocity added by the launch vehicle."""
    position, velocity, (radius, angle, v_rad, v_tan) = planet_conditions(setup, jd, 0)
    v_rad += setup.launch_dv[0] * (TU / AU)
    v_tan += setup.launch_dv[1] * (TU / AU)
    return position, velocity, (radius, angle, v_rad, v_tan)


@generic
def shoot(fly, masses, setup, member, states, leg_costs):
    """Evaluate one member. Returns False if an arc cannot be integrated."""
    if not np.isfinite(member).all():
        return False
    genes = setup.genes
    position, velocity, (radius, angle, v_rad, v_tan) = launch_conditions(setup, member[0])
    v_spacecraft = velocity  # replaced at each flyby
    mass = setup.mass

    for leg in range(setup.legs):
        flight_time = member[genes.time_of_flight[leg]] * 86400 / TU
        arrival = member[genes.departure[leg]] + member[genes.time_of_flight[leg]]

        if leg > 0:
            periapsis = member[genes.periapsis[leg - 1]]
            clockwise = len(genes.side) > 0 and member[genes.side[leg - 1]] == 1
            v_out, _ = gravity_assist(setup, leg, position, velocity, v_spacecraft, periapsis, clockwise)
            v_rad, v_tan, _ = lvlh_frame(position, v_out)[1]
        states[leg, FORWARD_START] = np.array([radius, angle, v_rad, v_tan, mass])
        flown, match = fly(setup, member, leg, True, states[leg, FORWARD_START], flight_time / 2)
        if not (flown and np.isfinite(match).all()):
            return False
        states[leg, FORWARD_END] = match
        start_mass, match_mass, excess = mass, match[4], 0.0

        for _ in range(MOST_FLIGHTS):
            mass, duty_cycle = masses(setup, member, leg, start_mass, match_mass, flight_time / 2, excess)
            if leg < setup.legs - 1:
                controls = member[genes.controls[leg] : genes.controls[leg] + 2]
                position, velocity, (radius, angle, v_rad, v_tan), (x, y), v_spacecraft = arrival_conditions(
                    setup, arrival, leg + 1, flight_time, mass, duty_cycle, controls[0], controls[1]
                )
                controls[0], controls[1] = x, y
            else:
                position, velocity, (radius, angle, v_rad, v_tan) = planet_conditions(setup, arrival, leg + 1)
            states[leg, BACKWARD_START] = np.array([radius, angle, v_rad, v_tan, mass])
            flown, match = fly(setup, member, leg, False, states[leg, BACKWARD_START], -flight_time / 2)
            if not (flown and np.isfinite(match).all()):
                return False
            if solar_parts(setup) != 2 or abs(match[4] - match_mass) <= SAME_MASS * match_mass:
                break
            excess += match[4] - match_mass
        else:
            return False
        states[leg, BACKWARD_END] = match
        leg_costs[leg] = match_cost(setup, leg, states[leg, FORWARD_END], states[leg, BACKWARD_END], flight_time)
    return True
