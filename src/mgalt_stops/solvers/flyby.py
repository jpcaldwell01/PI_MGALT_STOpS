"""Arrival at a flyby planet and the gravity assist there."""

import math

import numpy as np

from mgalt_stops.ephemeris.constants import AU
from mgalt_stops.ephemeris.state import body_state
from mgalt_stops.numerics.compiled import compiled
from mgalt_stops.numerics.vectors import cross, norm
from mgalt_stops.solvers.conditions import polar_state
from mgalt_stops.solvers.engine import power_share
from mgalt_stops.solvers.setup import TU

ROUNDING = 1e-12


@compiled
def limit_controls(x, y, step):
    """Shrink both controls in steps until they lie in the unit circle."""
    while math.sqrt(x**2 + y**2) > 1:
        x = x - step if x > 0 else x + step
        y = y - step if y > 0 else y + step
    return x, y


@compiled
def arrival_conditions(setup, jd, body, duration, mass, duty_cycle, x, y):
    """Spacecraft at the centre of a flyby planet, with its velocity changed by the engine.

    The largest velocity change follows Englander, Automated Solutions (2), for a leg of
    ``duration`` [TU] with an engine that is on for the share ``duty_cycle``. The controls ``x``
    and ``y`` are the parts of it added to the planet's velocity in these directions.
    With solar power, the thrust is the one at the planet.

    Returns the planet's position [km], velocity [km/s], the polar state, the limited
    controls and the spacecraft's heliocentric velocity [km/s].
    """
    position, velocity = body_state(setup.ephemeris, jd, body)
    thrust = setup.thrust
    if setup.solar_power:
        thrust *= power_share(norm(position) / AU)
    dv_max = duty_cycle * thrust * (duration * TU) / mass / 1000  # km/s
    x, y = limit_controls(x, y, setup.control_step)
    v_spacecraft = np.array([velocity[0] + x * dv_max, velocity[1] + y * dv_max, velocity[2]])
    return position, velocity, polar_state(position, v_spacecraft), (x, y), v_spacecraft


@compiled
def gravity_assist(setup, body, position, velocity, v_in, coefficient, clockwise):
    """Heliocentric velocity after a flyby [km/s] and its periapsis radius [km].

    ``coefficient`` from 0 to 1 places the periapsis between the lowest allowed radius and the sphere of
    influence. The planet's gravity turns the velocity relative to the planet, v_infinity, and keeps its
    length: Curtis, Orbital Mechanics for Engineering Students, section 8.9.

    ``clockwise`` is the side on which the spacecraft passes. Normally (False) it goes around the planet in the
    direction in which the planet goes around the Sun, counterclockwise seen from the north, and v_infinity
    turns the same way. If the spacecraft moves away from the Sun faster than the planet, it then passes behind
    the planet and gains speed. If it moves towards the Sun, it passes in front of the planet and loses speed.
    On the other side (True) all of this is the other way around.

    The turn lies in the plane through v_infinity that is closest to the plane of the planet's orbit. Of a part
    of v_infinity across that plane, the cosine of the turn is left.
    """
    mu, lowest = setup.body_mu[body], setup.min_flyby_radius[body]
    periapsis = coefficient * (setup.soi_radius[body] - lowest) + lowest
    v_infinity = v_in - velocity  # 8.72
    speed = norm(v_infinity)
    momentum = cross(position, velocity)
    left = cross(momentum, v_infinity)  # of v_infinity, in the plane of the orbit
    if norm(left) <= ROUNDING * norm(momentum) * speed:  # v_infinity is zero or straight across the orbit
        return v_in.copy(), periapsis  # no direction to turn to. The solvers only get here with zero
    if clockwise:
        left = -left
    turn = 2 * math.asin(1 / (1 + periapsis * speed**2 / mu))  # 8.54
    v_out = math.cos(turn) * v_infinity + math.sin(turn) * speed / norm(left) * left
    return velocity + v_out, periapsis
