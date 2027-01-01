"""What a solver returns."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Arc:
    """Trajectory from one planet to the match point, or to the end of a leg with forward shooting.

    States are [radius DU, angle deg, radial and tangential velocity DU/TU, mass kg],
    after three costates if the solver is indirect.
    """

    times: np.ndarray  # (samples,) [TU] since departure
    states: np.ndarray  # (samples, 5 or 8)

    @property
    def start(self):
        """State at the planet, without costates."""
        return self.states[0, -5:]

    @property
    def end(self):
        """State at the match point, without costates."""
        return self.states[-1, -5:]


@dataclass(frozen=True)
class SegmentedArc(Arc):
    """Arc of the direct solver, with the thrust of each segment in order of integration."""

    segment_times: np.ndarray  # (segments, 2) start and end [TU]
    segment_starts: np.ndarray  # (segments, 5) states
    thrust: np.ndarray  # (segments,) genes: thrust [N] or switch
    angle: np.ndarray  # (segments,) from the local horizontal, outwards is positive [deg]


@dataclass(frozen=True)
class Leg:
    """The flight from one planet to the next."""

    departure: float  # Julian date
    arrival: float  # Julian date
    departure_planet: np.ndarray  # position [km] and velocity [km/s]
    arrival_planet: np.ndarray
    forward: Arc  # from the departure to the match point
    backward: Arc | None  # from the arrival back to the match point, None with forward shooting

    @property
    def arcs(self) -> tuple[Arc, ...]:
        """The forward arc and, if there is one, the backward arc."""
        return (self.forward,) if self.backward is None else (self.forward, self.backward)

    @property
    def arrival_mass(self) -> float:
        """Mass that is left at the next planet [kg]."""
        return self.forward.end[4] if self.backward is None else self.backward.start[4]


@dataclass(frozen=True)
class Evaluation:
    """Cost of a member. Without match points if the integration failed.

    With forward shooting, the match point is the arrival and the backward states are the target.
    """

    cost: float
    leg_costs: np.ndarray  # (legs,)
    member: np.ndarray  # with its flyby controls limited to the unit circle
    dates: np.ndarray | None = None  # (legs, 2) departure and arrival, Julian dates
    forward_end: np.ndarray | None = None  # (legs, 5) states at the match point
    backward_end: np.ndarray | None = None  # (legs, 5)
    forward_start: np.ndarray | None = None  # (legs, 5) states at the departures
    backward_start: np.ndarray | None = None  # (legs, 5) states at the arrivals
    legs: tuple[Leg, ...] = ()  # the trajectory itself, only from ``evaluation.with_trajectory``

    @property
    def propellant(self) -> float:
        """What is burned until the arrival, as a share of the mass at launch. nan if the integration failed."""
        return np.nan if self.dates is None else float(1 - self.backward_start[-1, 4] / self.forward_start[0, 4])

    @property
    def flight_time(self) -> float:
        """From the launch to the last arrival [days]. nan if the integration failed."""
        return np.nan if self.dates is None else float(self.dates[-1, 1] - self.dates[0, 0])
