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
from mgalt_stops.solvers.result import Arc, Evaluation, Leg
from mgalt_stops.solvers.setup import TU, SolverSetup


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
    """Evaluate a member. Limits its flyby controls in place."""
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
        mass = steering.arrival_mass(leg, forward)

        if leg < setup.legs - 1:
            position, velocity, polar, controls, v_spacecraft = arrival_conditions(
                setup, arrival, leg + 1, *steering.flyby_engine(leg, mass), member[layout.controls(leg)].tolist()
            )
            member[layout.controls(leg)] = controls
        else:
            position, velocity, polar = planet_conditions(setup, arrival, leg + 1)
        backward = steering.backward(leg, [*polar, mass])
        legs.append(Leg(departure, arrival, departure_planet, np.concatenate((position, velocity)), forward, backward))

    forward_end = np.array([leg.forward.end for leg in legs])
    backward_end = np.array([leg.backward.end for leg in legs])
    times = np.array([steering.flight_times(leg) for leg in range(setup.legs)])
    costs = match_costs(setup, _angle_in_circle(forward_end), _angle_in_circle(backward_end), times)
    return Evaluation(
        np.sum(costs),
        costs,
        member,
        np.array([(leg.departure, leg.arrival) for leg in legs]),
        forward_end,
        backward_end,
        tuple(legs),
    )


def _angle_in_circle(states):
    states = states.copy()
    states[:, 1] = (states[:, 1] / 360 - np.floor(states[:, 1] / 360)) * 360
    return states
