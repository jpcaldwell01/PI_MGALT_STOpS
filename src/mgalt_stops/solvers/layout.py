"""Where each variable of a trajectory sits in a member of the population, as in Eqs. 2.10 to 2.13 of the thesis.

A member lists, for each leg: departure date, the leg's steering variables and time of
flight. Before the time of flight of every leg that ends in a flyby come the periapsis
coefficient and the two velocity controls of that flyby. If flybys may pass on both sides
of a planet, the choice of the side comes before them.

    indirect: [JD, 3 departure costates, 3 arrival costates, ([side,] rp, x, y,) days, JD, ...]
    direct:   [JD, (thrust, angle) for each segment,         ([side,] rp, x, y,) days, JD, ...]

The indirect solver with forward shooting has a single leg and only the departure costates.
"""

from typing import NamedTuple

import numpy as np


class GeneTable(NamedTuple):
    """The layout for compiled code: the (first) index of each group of variables, for every leg."""

    departure: np.ndarray
    steering: np.ndarray
    side: np.ndarray  # empty if the side is fixed
    periapsis: np.ndarray  # this and the others of a flyby are not there for the last leg
    controls: np.ndarray
    time_of_flight: np.ndarray


class GeneLayout(NamedTuple):
    """The place of each variable in a member. ``leg`` counts from 0, and a flyby belongs to the leg that ends in it."""

    legs: int
    steering: int  # steering variables per leg
    sides: bool = False  # whether each flyby has a variable for its side of the planet

    @property
    def stride(self):
        """Distance between two departure dates."""
        return self.steering + 5 + self.sides

    @property
    def size(self):
        """Number of variables of a member."""
        return self.legs * self.stride - 3 - self.sides

    def departure(self, leg):
        """Departure date [Julian date]. Only the first one is free, the others follow from the flight times."""
        return leg * self.stride

    def leg_genes(self, leg):
        """Everything from the departure of a leg up to the next departure."""
        return slice(self.departure(leg), min(self.departure(leg + 1), self.size))

    def time_of_flight(self, leg):
        """Time of flight [days]."""
        return self.size - 1 if leg == self.legs - 1 else (leg + 1) * self.stride - 1

    def steering_genes(self, leg):
        """Costates, or thrust and angle of each segment, for the forward arc and then for the backward arc."""
        first = leg * self.stride + 1
        return slice(first, first + self.steering)

    def side(self, leg):
        """Side of the planet for the flyby at the end of a leg, see ``flyby.gravity_assist``. Only with ``sides``."""
        return (leg + 1) * self.stride - 5

    def periapsis(self, leg):
        """Periapsis coefficient (0 to 1) of the flyby at the end of a leg."""
        return (leg + 1) * self.stride - 4

    def controls(self, leg):
        """Controls (-1 to 1) of the velocity change before the flyby at the end of a leg."""
        return slice((leg + 1) * self.stride - 3, (leg + 1) * self.stride - 1)

    def table(self) -> GeneTable:
        """All places as arrays, which the compiled solvers can read."""
        legs, flybys = range(self.legs), range(self.legs - 1)
        return GeneTable(
            np.array([self.departure(leg) for leg in legs]),
            np.array([self.steering_genes(leg).start for leg in legs]),
            np.array([self.side(leg) for leg in flybys if self.sides], dtype=int),
            np.array([self.periapsis(leg) for leg in flybys], dtype=int),
            np.array([self.controls(leg).start for leg in flybys], dtype=int),
            np.array([self.time_of_flight(leg) for leg in legs]),
        )

    @property
    def dates(self):
        """Departure date, every time of flight, then the dates of the flybys."""
        return (
            [0]
            + [self.time_of_flight(leg) for leg in range(self.legs)]
            + [self.departure(leg) for leg in range(1, self.legs)]
        )
