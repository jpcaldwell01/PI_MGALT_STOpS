"""Forward-backward shooting over all legs, shared by the indirect and the direct solver.

Each leg is integrated forward from its departure planet and backward from its arrival
planet to the match point in the middle. The cost is the gap between both arcs.
"""

from typing import Protocol

import numpy as np

from mgalt_stops.ephemeris.constants import AU
from mgalt_stops.solvers.conditions import lvlh_frame, planet_conditions
from mgalt_stops.solvers.cost import match_costs
from mgalt_stops.solvers.flyby import arrival_conditions, gravity_assist
from mgalt_stops.solvers.layout import GeneLayout
from mgalt_stops.solvers.result import Arc, Evaluation, IntegrationError, Leg
from mgalt_stops.solvers.setup import TU, SolverSetup

FAILURE_COST = 9999999999999999


class Steering(Protocol):
    """How a solver turns the genes of a leg into arcs."""

    def forward(self, leg: int, days: float, state) -> Arc:
        """Arc from the departure state (with mass). ``days`` is the length of the leg."""

    def arrival_mass(self, leg: int, forward: Arc) -> float: ...

    def backward(self, leg: int, state) -> Arc: ...

    def flyby_engine(self, leg: int, arrival_mass: float) -> tuple[float, float, float]:
        """Duration [TU], mass [kg] and duty cycle for the velocity change before a flyby."""

    def flight_times(self, leg: int) -> tuple[float, float]:
        """Times of both arcs [TU] for the time term of the cost."""


def shoot(setup: SolverSetup, layout: GeneLayout, member: np.ndarray, steering: Steering) -> Evaluation:
    """Evaluate a member. Limits its flyby controls in place.

    A failed integration gives ``FAILURE_COST``, divided over the legs.
    """
    try:
        legs, times = _solve_legs(setup, layout, member, steering)
    except IntegrationError:
        return Evaluation(FAILURE_COST, np.full(setup.legs, FAILURE_COST / setup.legs), member)
    forward_end = np.array([leg.forward.end for leg in legs])
    backward_end = np.array([leg.backward.end for leg in legs])
    costs = match_costs(setup, forward_end, backward_end, times)
    return Evaluation(
        np.sum(costs),
        costs,
        member,
        np.array([(leg.departure, leg.arrival) for leg in legs]),
        forward_end,
        backward_end,
        tuple(legs),
    )


def _solve_legs(setup, layout, member, steering):
    """All legs, and the times of both arcs of each [TU]."""
    legs = []
    position, velocity, polar = planet_conditions(setup, member[0], 0)
    v_rad, v_tan = (v + dv * (TU / AU) for v, dv in zip(polar[2:], setup.launch_dv, strict=True))
    mass = setup.mass
    v_spacecraft = None  # set at each flyby

    for leg in range(setup.legs):
        departure = member[layout.departure(leg)]
        arrival = departure + member[layout.time_of_flight(leg)]
        departure_planet = np.concatenate((position, velocity))
        if leg > 0:
            v_out, _ = gravity_assist(setup, leg, position, velocity, v_spacecraft, member[layout.periapsis(leg - 1)])
            v_rad, v_tan, _ = lvlh_frame(position, v_out)[1]

        forward = steering.forward(leg, arrival - departure, [polar[0], polar[1], v_rad, v_tan, mass])
        _check_end(forward)
        mass = steering.arrival_mass(leg, forward)

        if leg < setup.legs - 1:
            position, velocity, polar, controls, v_spacecraft = arrival_conditions(
                setup, arrival, leg + 1, *steering.flyby_engine(leg, mass), member[layout.controls(leg)].tolist()
            )
            member[layout.controls(leg)] = controls
        else:
            position, velocity, polar = planet_conditions(setup, arrival, leg + 1)
        backward = steering.backward(leg, [*polar, mass])
        _check_end(backward)
        legs.append(Leg(departure, arrival, departure_planet, np.concatenate((position, velocity)), forward, backward))

    return legs, np.array([steering.flight_times(leg) for leg in range(setup.legs)])


def _check_end(arc):
    if not np.isfinite(arc.end).all():
        raise IntegrationError("the state at the match point is not a number")
