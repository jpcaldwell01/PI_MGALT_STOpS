"""The legs of any mission as numbers that a model can learn from, and members made from its answers.

A model that has seen the legs of many missions can only help with a new one if similar legs look similar to it. So
every leg is measured with the orbit of its first planet: distances by its radius, times by its motion, velocities by
that of a circular orbit there. Then a leg from Earth to Mars and one from Venus to Earth are much the same, and the
date only matters through the places of the planets.

Each leg is described by two sets of numbers:

- its circumstances, which are known before the leg is steered: where the two planets are and how they move, the flight
  time, the velocity at the start, and what the engine can do with the mass that is left,
- the choices that are open: the thrust of both arcs, and the velocity at which the spacecraft meets the next planet.

The thrust of an arc is described by its direction at the planet and by how fast it turns, in the same way as in
``islands.lm.aim_costates``. The three costates follow from that. They are hard to learn themselves, because very
different ones can mean nearly the same thrust.
"""

from typing import NamedTuple

import numpy as np

from mgalt_stops.ephemeris.constants import AU, SECONDS_PER_DAY, TU_DAYS
from mgalt_stops.numerics.compiled import compiled
from mgalt_stops.solvers.engine import power_share
from mgalt_stops.solvers.setup import FORWARD_ONLY, INDIRECT, LT_INDIRECT, MU, SEGMENTED, TU, force

KMS = TU / AU  # km/s in DU/TU
CIRCUMSTANCES, CHOICES = 13, 10  # numbers for each leg
FASTEST_TURN = 6.0  # of the thrust, as the inverse hyperbolic sine of its rate
SMALLEST_SIZE, LARGEST_SIZE = -6.0, np.log(2) / 2  # of the first two costates, as a logarithm
SMALLEST_TANGENTIAL = 1e-3  # costate, which another one is divided by
LEAST_MASS = 0.03  # that is left for the steering of a leg, as a share of the mass at launch
ARC_STEPS = 48  # of the integration that turns costates into thrust angles


class Place(NamedTuple):
    """Where many spacecraft or planets are, in the plane of the solvers."""

    radius: np.ndarray  # (n,) [DU]
    angle: np.ndarray  # (n,) [rad]
    velocity: np.ndarray  # (n, 2) radial and tangential [DU/TU]


def planet_places(ephemeris, body, dates) -> Place:
    """A planet of the mission at many dates. In a straight line between two samples, which is exact enough here."""
    after = np.clip(np.searchsorted(ephemeris.jd, dates), 1, len(ephemeris.jd) - 1)
    first, last = ephemeris.jd[after - 1], ephemeris.jd[after]
    share = np.clip((dates - first) / (last - first), 0, 1)
    rows = slice(3 * body, 3 * body + 3)
    position, velocity = (
        table[rows, after - 1] * (1 - share) + table[rows, after] * share
        for table in (ephemeris.positions / AU, ephemeris.velocities * KMS)
    )
    radius = np.linalg.norm(position, axis=0)
    radial = np.sum(position * velocity, axis=0) / radius
    tangential = np.sqrt(np.maximum(np.sum(velocity**2, axis=0) - radial**2, 0))
    return Place(radius, np.arctan2(position[1], position[0]), np.stack((radial, tangential), axis=1))


def describe(start: Place, planet: Place, days, mass, thrust, mass_flow, ends_in_flyby) -> np.ndarray:
    """The circumstances of legs (n, CIRCUMSTANCES), each number with a size of about 1.

    ``start`` is the spacecraft when the leg begins and ``planet`` the next planet when it arrives. ``days`` is the
    flight time, ``mass`` that at the start [kg], ``thrust`` in N and ``mass_flow`` in kg/s.
    """
    speed, planet_speed = np.sqrt(MU / start.radius), np.sqrt(MU / planet.radius)  # of circular orbits
    time = days / TU_DAYS * speed / start.radius  # 2 pi is one turn of the first planet around the Sun
    angle = planet.angle - start.angle
    return np.stack(
        (
            np.log(planet.radius / start.radius),
            np.cos(angle),
            np.sin(angle),
            np.cos(angle - time),  # the next planet as seen from the first one at the arrival
            np.sin(angle - time),
            np.log(time / 6),
            np.log(30 * force(thrust) / mass * start.radius**2 / MU),  # thrust against the pull of the Sun
            2 * mass_flow * days * SECONDS_PER_DAY / mass,  # share of the mass that the leg burns
            4 * start.velocity[:, 0] / speed,
            4 * (start.velocity[:, 1] / speed - 1),
            8 * planet.velocity[:, 0] / planet_speed,
            8 * (planet.velocity[:, 1] / planet_speed - 1),
            np.broadcast_to(np.asarray(ends_in_flyby, dtype=float), len(days)),
        ),
        axis=1,
    )


def _engine(setup, radius):
    """Thrust [N] and mass flow [kg/s] of a leg. With solar power, those at the distance where it starts."""
    if not setup.solar_power:
        return setup.thrust, setup.mass_flow
    share = np.array([power_share(r) for r in radius])
    return setup.thrust * share, setup.mass_flow * (share if setup.flow_follows_thrust else 1)


def thrust_numbers(costates, place: Place) -> np.ndarray:
    """Cosine and sine of the thrust direction, its turning rate and the size of the costates (n, 4), from costates."""
    l1, l2, l3 = costates.T
    (radial, tangential), radius = place.velocity.T, place.radius
    squares = l1**2 + l2**2
    size = np.sqrt(squares)
    # The direction is (-l2, -l1). How it turns follows from the equations of motion, see ``solvers.eom``
    first = -l3 + tangential * l2 / radius
    second = (-2 * tangential * l1 + radial * l2) / radius
    rate = (first * l2 - l1 * second) / squares / (tangential / radius)
    return np.stack((-l2 / size, -l1 / size, np.arcsinh(rate), np.log(size)), axis=1)


def costates_for(numbers, place: Place) -> np.ndarray:
    """The costates (n, 3) that belong to ``thrust_numbers``, no larger than 1."""
    cos, sin, rate, size = numbers.T
    (radial, tangential), radius = place.velocity.T, place.radius
    size = np.exp(np.clip(size, SMALLEST_SIZE, LARGEST_SIZE)) / np.maximum(np.hypot(cos, sin), 1e-9)
    l1, l2 = -size * sin, -size * cos
    l2 = np.copysign(np.maximum(np.abs(l2), SMALLEST_TANGENTIAL), l2)
    motion = tangential / radius
    rate = np.sinh(np.clip(rate, -FASTEST_TURN, FASTEST_TURN)) * motion
    second = (-2 * tangential * l1 + radial * l2) / radius
    first = (rate * (l1**2 + l2**2) + l1 * second) / l2
    costates = np.stack((l1, l2, motion * l2 - first), axis=1)
    return costates / np.maximum(1, np.abs(costates).max(axis=1, keepdims=True))


def thrust_directions(costates, place: Place, mass, thrust, mass_flow, days, backward) -> np.ndarray:
    """Cosine and sine of the thrust (n, ARC_STEPS + 1, 2) at even times of an arc over ``days``, for direct solvers.

    Integrates the equations of the indirect solver with the classic Runge-Kutta method and fixed steps, for all arcs
    at once. That is not exact, but these arcs are only a start for a search.
    """
    count = len(days)
    state = np.column_stack((costates, place.radius, place.velocity, mass))
    step = (-1 if backward else 1) * days / TU_DAYS / ARC_STEPS
    push, flow = (np.broadcast_to(value, count).astype(float) for value in (force(thrust), mass_flow * TU))
    directions = np.empty((count, ARC_STEPS + 1, 2))
    _fly(state, step, push, flow, directions)
    return directions


@compiled
def _fly(states, steps, pushes, flows, directions):
    """Fill in ``directions`` (n, times, 2), one arc after the other."""
    for arc in range(len(states)):
        state, step = states[arc], steps[arc]
        for i in range(directions.shape[1]):
            l1, l2 = _limited(state[0], -1.0, 1.0), _limited(state[1], -1.0, 1.0)
            size = np.hypot(l1, l2) + 1e-15
            directions[arc, i, 0], directions[arc, i, 1] = -l2 / size, -l1 / size
            k1 = _rates(state, pushes[arc], flows[arc])
            k2 = _rates(state + step / 2 * k1, pushes[arc], flows[arc])
            k3 = _rates(state + step / 2 * k2, pushes[arc], flows[arc])
            k4 = _rates(state + step * k3, pushes[arc], flows[arc])
            state = state + step / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            for k in range(len(state)):  # an arc that runs into the Sun is useless, but must stay a number
                state[k] = 0.0 if np.isnan(state[k]) else _limited(state[k], -1e4, 1e6)


@compiled
def _rates(state, push, flow):
    """As ``solvers.eom.indirect_rates``, without the angle, and with limits that keep useless arcs from failing."""
    l1, l2, l3 = _limited(state[0], -1.0, 1.0), _limited(state[1], -1.0, 1.0), _limited(state[2], -1.0, 1.0)
    radius, radial, tangential, mass = max(state[3], 0.05), state[4], state[5], max(state[6], 1.0)
    size = np.hypot(l1, l2) + 1e-15
    return np.array(
        (
            -l3 + tangential * l2 / radius,
            (-2 * tangential * l1 + radial * l2) / radius,
            (tangential**2 * l1 - radial * tangential * l2) / radius**2 - 2 * MU * l1 / radius**3.0,
            radial,
            tangential**2 / radius - MU / radius**2 - push * l1 / size / mass,
            -radial * tangential / radius - push * l2 / size / mass,
            -flow,
        )
    )


@compiled
def _limited(value, low, high):
    """A value, or the limit that it is beyond."""
    return min(max(value, low), high)


def leg_examples(problem, evaluations) -> tuple[np.ndarray, np.ndarray]:
    """Circumstances and choices of every leg of some members of the solver INDIRECT, leg after leg."""
    setup, layout = problem.setup, problem.space.layout
    members = np.array([evaluation.member for evaluation in evaluations])
    circumstances, choices = [], []
    for leg in range(layout.legs):
        starts, ends = (
            np.array([states[leg] for states in side])
            for side in ([e.forward_start for e in evaluations], [e.backward_start for e in evaluations])
        )
        start, end = (Place(s[:, 0], np.radians(s[:, 1]), s[:, 2:4]) for s in (starts, ends))
        days = members[:, layout.time_of_flight(leg)]
        planet = planet_places(setup.ephemeris, leg + 1, members[:, layout.departure(leg)] + days)
        ends_in_flyby = leg < layout.legs - 1
        controls = np.zeros((len(members), 2))
        if ends_in_flyby:
            controls = _turned(members[:, layout.controls(leg)], -end.angle)
        genes = layout.steering_genes(leg).start
        circumstances.append(describe(start, planet, days, starts[:, 4], *_engine(setup, start.radius), ends_in_flyby))
        choices.append(
            np.hstack(
                (
                    thrust_numbers(members[:, genes : genes + 3], start),
                    thrust_numbers(members[:, genes + 3 : genes + 6], end),
                    controls,
                )
            )
        )
    return np.vstack(circumstances), np.vstack(choices)


def steer(problem, rng, members, draw) -> np.ndarray:
    """Give ``members`` the thrust and the flyby controls that a model draws. Dates and periapsides stay as they are.

    ``draw(circumstances, rng)`` returns choices (n, CHOICES). It is asked for one leg after the other, because each
    leg begins with the velocity and the mass that the one before has left.
    """
    setup, layout, solver = problem.setup, problem.space.layout, problem.mission.solver
    members = members.copy()
    mass = np.full(len(members), setup.mass)
    start = planet_places(setup.ephemeris, 0, members[:, 0])
    if solver not in FORWARD_ONLY:
        start = start._replace(velocity=start.velocity + setup.launch_dv * KMS)
    for leg in range(layout.legs):
        days = members[:, layout.time_of_flight(leg)]
        planet = planet_places(setup.ephemeris, leg + 1, members[:, layout.departure(leg)] + days)
        ends_in_flyby = leg < layout.legs - 1
        thrust, mass_flow = _engine(setup, start.radius)
        choices = draw(describe(start, planet, days, mass, thrust, mass_flow, ends_in_flyby), rng)
        start_mass = mass
        burned = mass_flow * days * SECONDS_PER_DAY
        mass = np.maximum(mass - burned, LEAST_MASS * setup.mass)

        end = planet
        if ends_in_flyby:
            controls = choices[:, 8:10]
            controls = controls / np.maximum(1, np.linalg.norm(controls, axis=1, keepdims=True))
            members[:, layout.controls(leg)] = _turned(controls, planet.angle)
            # As in ``solvers.flyby.arrival_conditions``
            largest = thrust * days * SECONDS_PER_DAY / mass / 1000 * KMS
            relative = controls * largest[:, None]
            end = planet._replace(velocity=planet.velocity + relative)

        forward = costates_for(choices[:, :4], start)
        backward = costates_for(choices[:, 4:8], end)
        genes = layout.steering_genes(leg)
        if solver in SEGMENTED:
            engine = thrust, mass_flow, days / 2
            arcs = (
                thrust_directions(forward, start, start_mass, *engine, backward=False),
                thrust_directions(backward, end, mass, *engine, backward=True),
            )
            members[:, genes] = _segment_genes(problem, genes, arcs)
        elif solver == LT_INDIRECT:
            members[:, genes] = forward
        elif solver == INDIRECT:
            members[:, genes] = np.hstack((forward, backward))

        if ends_in_flyby:
            turn = _flyby_turn(setup, leg + 1, members[:, layout.periapsis(leg)], np.linalg.norm(relative, axis=1))
            if layout.sides:
                turn = np.where(members[:, layout.side(leg)] == 1, -turn, turn)
            start = planet._replace(velocity=planet.velocity + _turned(relative, turn))
    return members


def _turned(vectors, angles):
    """Vectors (n, 2) turned to the left by angles [rad]."""
    cos, sin = np.cos(angles), np.sin(angles)
    x, y = vectors.T
    return np.stack((x * cos - y * sin, x * sin + y * cos), axis=1)


def _flyby_turn(setup, body, coefficient, speed):
    """Angle by which a flyby turns the velocity relative to the planet, see ``solvers.flyby.gravity_assist``."""
    lowest = setup.min_flyby_radius[body]
    periapsis = coefficient * (setup.soi_radius[body] - lowest) + lowest
    return 2 * np.arcsin(1 / (1 + periapsis * (speed / KMS) ** 2 / setup.body_mu[body]))


def _segment_genes(problem, genes, arcs):
    """Full thrust in the direction that both arcs have in the middle of each segment."""
    setup, low = problem.setup, problem.space.low[genes]
    middles = (np.arange(setup.segments) + 0.5) / setup.segments * 2  # from 0 at the start to 1 at the match point
    first = middles <= 1
    forward, backward = arcs
    directions = np.concatenate(
        (
            forward[:, np.rint(middles[first] * ARC_STEPS).astype(int)],
            backward[:, np.rint((2 - middles[~first]) * ARC_STEPS).astype(int)],
        ),
        axis=1,
    )
    values = np.empty((len(directions), 2 * setup.segments))
    values[:, 0::2] = setup.thrust if setup.variable_thrust else 1
    angles = np.degrees(np.arctan2(directions[:, :, 1], directions[:, :, 0]))
    values[:, 1::2] = low[1::2] + (angles - low[1::2]) % 360
    return values
