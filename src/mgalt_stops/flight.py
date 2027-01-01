"""The best trajectory in the units that people read: dates, AU, km/s and N. The figures, the live page and the report
take it from here."""

import math
from dataclasses import dataclass

import numpy as np

from mgalt_stops.ephemeris.constants import AU, BODIES, SECONDS_PER_DAY, TU_DAYS
from mgalt_stops.ephemeris.two_body import orbit
from mgalt_stops.problem import Problem
from mgalt_stops.solvers.direct import direct_masses
from mgalt_stops.solvers.encounter import cartesian_path
from mgalt_stops.solvers.engine import power_share
from mgalt_stops.solvers.eom import SMALLEST_COSTATE
from mgalt_stops.solvers.evaluation import with_trajectory
from mgalt_stops.solvers.flyby import arrival_conditions, gravity_assist
from mgalt_stops.solvers.indirect import indirect_masses
from mgalt_stops.solvers.result import Arc, Evaluation
from mgalt_stops.solvers.setup import INDIRECT, SEGMENTED, TU

SPEED_UNIT = AU / TU  # DU/TU [km/s]
PER_REVOLUTION = 72  # points at least, so that it looks round
ORBIT_MARGIN = 1.01  # draws a little more than one revolution, so that the orbits close
VIEW_MARGIN = 1.12  # around the orbits
FAR_APART = 2.2  # ratio of two planet orbits, from which on the inner ones get their own view


@dataclass(frozen=True)
class Track:
    """Points of one arc in the order of the flight. Where the engine switches, the same date is there twice."""

    dates: np.ndarray  # (points,) Julian dates
    positions: np.ndarray  # (points, 2) heliocentric x and y, seen from the north of the ecliptic [AU]
    radius: np.ndarray  # from the Sun [AU]
    speed: np.ndarray  # around the Sun [km/s]
    mass: np.ndarray  # [kg]
    thrust: np.ndarray  # [N]
    available: np.ndarray  # largest thrust at this place [N]
    # Of the thrust from the local horizontal, outwards is positive, -180 to 180 deg. nan where the engine is off
    angle: np.ndarray
    direction: np.ndarray  # (points, 2) of the thrust in the plane of ``positions``, length 1. nan like the angle
    segment: np.ndarray  # which segment each point belongs to. All 0 for a thrust that turns steadily
    revolutions: float  # around the Sun


@dataclass(frozen=True)
class Gap:
    """How far the two arcs of a leg miss each other. With forward shooting, how far the leg misses its target."""

    ends: np.ndarray  # (2, 2) the positions between which the gap is [AU]
    distance: float  # [AU]
    speed: float  # [km/s]


@dataclass(frozen=True)
class Encounter:
    """A planet when the spacecraft is there."""

    number: int  # from 1
    body: str
    kind: str  # 'departure', 'flyby' or 'arrival'
    date: float  # Julian date
    position: np.ndarray  # (2,) [AU]
    orbit: np.ndarray  # (points, 2) one revolution of the planet [AU]


@dataclass(frozen=True)
class Flyby:
    """What the planet does to the velocity. Everything relative to the planet, unless it says otherwise."""

    encounter: Encounter
    periapsis: float  # from the centre [km]
    height: float  # of the periapsis above the surface [km]
    lowest: float  # height that is allowed [km]
    v_infinity: float  # [km/s], the same before and after
    turn: float  # of the velocity [deg]
    eccentricity: float  # of the hyperbola
    incoming: np.ndarray  # (2,) direction of the velocity before, in a frame with x away from the Sun
    outgoing: np.ndarray  # (2,) and y the way the planet moves around it
    speed_before: float  # around the Sun [km/s]
    speed_after: float


@dataclass(frozen=True)
class Flight:
    """One trajectory as people look at it: arcs, gaps, planets and flybys."""

    tracks: list[tuple[Track, ...]]  # by leg: one or two arcs
    gaps: list[Gap]  # one for each leg
    encounters: list[Encounter]
    flybys: list[Flyby]
    closed: bool  # see ``Problem.is_closed``

    @property
    def dates(self):
        """Julian dates of the departure, each flyby and the arrival."""
        return [encounter.date for encounter in self.encounters]

    @property
    def views(self) -> list[float]:
        """Half the width of the views that show it all [AU]. There is a second one, if some of the planets are much
        closer to the Sun than the others."""
        sizes = sorted(np.max(np.hypot(*encounter.orbit.T)) for encounter in self.encounters)
        flown = max(np.max(track.radius) for leg in self.tracks for track in leg)
        views = [VIEW_MARGIN * max(sizes[-1], flown)]
        jumps = [outer / inner for inner, outer in zip(sizes, sizes[1:], strict=False)]
        if jumps and max(jumps) > FAR_APART:
            views.append(1.3 * sizes[int(np.argmax(jumps))])
        return views


def describe_flight(problem: Problem, evaluation: Evaluation, points: int = 400, orbit_points: int = 500) -> Flight:
    """Needs an evaluation with its trajectory. ``points`` is about how many each arc has, or more if it goes around
    the Sun many times."""
    turns = max(_revolutions(arc) for leg in evaluation.legs for arc in leg.arcs)
    if points < turns * PER_REVOLUTION:
        points = int(turns * PER_REVOLUTION)
        samples = points if problem.mission.solver not in SEGMENTED else max(2, points // 5)
        evaluation = with_trajectory(problem.mission.solver, problem.setup, evaluation, samples)
    bodies, legs = problem.mission.bodies, evaluation.legs
    planets = [legs[0].departure_planet] + [leg.arrival_planet for leg in legs]
    dates = [legs[0].departure] + [leg.arrival for leg in legs]
    encounters = [
        Encounter(
            i + 1,
            body,
            "departure" if i == 0 else "arrival" if i == len(legs) else "flyby",
            date,
            planet[:2] / AU,
            orbit(planet, BODIES[body].period * ORBIT_MARGIN * SECONDS_PER_DAY, orbit_points)[:, :2] / AU,
        )
        for i, (body, date, planet) in enumerate(zip(bodies, dates, planets, strict=True))
    ]
    tracks = [tuple(_track(problem, leg, arc, arc is leg.backward, points) for arc in leg.arcs) for leg in legs]
    gaps = [_gap(*ends) for ends in zip(evaluation.forward_end, evaluation.backward_end, strict=True)]
    flybys = [_flyby(problem, evaluation, leg, encounters[leg + 1]) for leg in range(len(legs) - 1)]
    return Flight(tracks, gaps, encounters, flybys, problem.is_closed(evaluation))


def _track(problem, leg, arc, is_backward, points):
    """An arc in the order of the flight. Calculates the thrust again from the genes or the costates."""
    setup, solver = problem.setup, problem.mission.solver
    if solver in SEGMENTED:
        segments = len(arc.thrust)
        size = len(arc.times) // segments
        kept = np.unique(np.linspace(0, size - 1, min(size, max(2, -(-points // segments)))).astype(int))
        chosen = (np.arange(segments)[:, None] * size + kept).ravel()
        segment = np.repeat(np.arange(segments), len(kept))
        phi = np.radians(arc.angle[segment])
        throttle = arc.thrust[segment] / setup.thrust if setup.variable_thrust else (arc.thrust[segment] != 0) * 1.0
    else:
        chosen = np.unique(np.linspace(0, len(arc.times) - 1, min(len(arc.times), points)).astype(int))
        segment, throttle = np.zeros(len(chosen), dtype=int), np.ones(len(chosen))
        phi = np.arctan2(*-_steering_costates(solver, arc)[chosen].T)
    if is_backward:  # its points run from the arrival to the match point
        chosen, segment, phi, throttle = chosen[::-1], segment[::-1], phi[::-1], throttle[::-1]

    states = arc.states[chosen, -5:]
    path = cartesian_path(states)
    share = np.array([power_share(r) for r in states[:, 0]]) if setup.solar_power else np.ones(len(states))
    available = setup.thrust * share
    thrust = throttle * available
    phi = np.where(thrust > 0, phi, np.nan)
    along = np.radians(states[:, 1]) + np.pi / 2 - phi  # the local horizontal is 90 deg ahead of the position
    start = leg.departure if arc is leg.forward else leg.arrival - arc.times[0] * TU_DAYS
    return Track(
        start + arc.times[chosen] * TU_DAYS,
        path[:, :2],
        states[:, 0],
        np.hypot(states[:, 2], states[:, 3]) * SPEED_UNIT,
        states[:, 4],
        thrust,
        available,
        (np.degrees(phi) + 180) % 360 - 180,
        np.column_stack((np.cos(along), np.sin(along))),
        segment,
        _revolutions(arc),
    )


def _revolutions(arc):
    """How often an arc goes around the Sun."""
    return float(np.ptp(arc.states[:, -4]) / 360)


def _steering_costates(solver, arc: Arc):
    """The two costates that steer, as the equations of motion see them (points, 2)."""
    costates = arc.states[:, :2]
    if solver == INDIRECT:  # see ``eom.indirect_rates``
        costates = np.clip(costates, -1, 1)
        costates = np.where(costates == 0, SMALLEST_COSTATE, costates)
    return costates


def _gap(forward, backward):
    ends = cartesian_path(np.array([forward, backward], dtype=float))
    difference = ends[1] - ends[0]
    return Gap(ends[:, :2], float(np.hypot(*difference[:2])), float(np.hypot(*difference[2:]) * SPEED_UNIT))


def _flyby(problem, evaluation, leg, encounter):
    """The velocities at a flyby. The solvers only keep those around the Sun, so this repeats their calculation."""
    setup, member, body = problem.setup, evaluation.member, leg + 1
    flight_time = member[setup.genes.time_of_flight[leg]] * SECONDS_PER_DAY / TU
    masses = direct_masses if problem.mission.solver in SEGMENTED else indirect_masses
    start, match = evaluation.forward_start[leg, 4], evaluation.forward_end[leg, 4]
    duty_cycle = masses(setup, member, leg, float(start), float(match), flight_time / 2, 0.0)[1]
    x, y = member[setup.genes.controls[leg] : setup.genes.controls[leg] + 2]
    mass = float(evaluation.backward_start[leg, 4])
    position, velocity, _, _, v_in = arrival_conditions(
        setup, encounter.date, body, flight_time, mass, duty_cycle, x, y
    )
    clockwise = len(setup.genes.side) > 0 and bool(member[setup.genes.side[leg]] == 1)
    v_out, periapsis = gravity_assist(
        setup, body, position, velocity, v_in, float(member[setup.genes.periapsis[leg]]), clockwise
    )
    before, after = v_in - velocity, v_out - velocity
    speed = float(np.linalg.norm(before))
    eccentricity = 1 + periapsis * speed**2 / setup.body_mu[body]
    return Flyby(
        encounter,
        periapsis,
        periapsis - BODIES[encounter.body].radius,
        BODIES[encounter.body].min_flyby_radius - BODIES[encounter.body].radius,
        speed,
        2 * math.degrees(math.asin(1 / eccentricity)) if speed else 0.0,
        eccentricity,
        *(_from_the_sun(position, velocity, v) for v in (before, after)),
        float(np.linalg.norm(v_in)),
        float(np.linalg.norm(v_out)),
    )


def _from_the_sun(position, velocity, vector):
    """Direction of a vector in the plane of the ecliptic, with x away from the Sun and y the way the planet moves."""
    outward = position[:2] / np.linalg.norm(position[:2])
    forward = np.array([-outward[1], outward[0]])
    forward *= np.sign(forward @ velocity[:2])
    turned = np.array([outward @ vector[:2], forward @ vector[:2]])
    length = np.linalg.norm(turned)
    return turned / length if length else turned
