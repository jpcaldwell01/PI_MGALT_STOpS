"""Conversion of heliocentric states to the polar states of the solvers."""

import math

import numpy as np

from mgalt_stops.ephemeris.constants import AU, SUN_MU
from mgalt_stops.ephemeris.state import body_state
from mgalt_stops.numerics.compiled import compiled
from mgalt_stops.numerics.vectors import cross, dot, norm
from mgalt_stops.solvers.setup import TU


@compiled
def lvlh_frame(position, velocity):
    """Local vertical, local horizontal frame of a heliocentric state [km, km/s].

    Returns the rotation (radial, tangential and normal unit vectors as columns) and
    the velocity in that frame [DU/TU].
    """
    r, v = position * (1 / AU), velocity * (TU / AU)
    radial = r / norm(r)
    normal = cross(r, v)
    normal = normal / norm(normal)
    if normal[2] < 0:  # keep it on the northern side of the ecliptic, so that flying backward has a negative velocity
        normal = -normal
    tangential = cross(normal, radial)
    rotation = np.stack((radial, tangential, normal), axis=1)
    return rotation, np.array([dot(radial, v), dot(tangential, v), dot(normal, v)])


@compiled
def polar_state(position, velocity):
    """Radius [DU], angle [0 to 360 deg], radial and tangential velocity [DU/TU]."""
    r = position * (1 / AU)
    angle = math.degrees(math.atan2(r[1], r[0]))
    if angle < 0:
        angle = 360 + angle
    v = lvlh_frame(position, velocity)[1]
    return norm(r), angle, v[0], v[1]


@compiled
def planet_conditions(setup, jd, body):
    """Position [km], velocity [km/s] and polar state of a planet at a Julian date."""
    position, velocity = body_state(setup.ephemeris, jd, body)
    return position, velocity, polar_state(position, velocity)


@compiled
def orbit_state(position, velocity, angle):
    """Polar state, as ``polar_state``, where an orbit reaches an ecliptic longitude [deg].

    The orbit is that of two-body motion through a position [km] and velocity [km/s]. With the unit
    normal n and the eccentricity vector e, the state in the direction d is r = h^2 / mu / (1 + e.d) and
    v = mu / h * n x (e + d), see Curtis, Orbital Mechanics for Engineering Students, chapter 2.
    MGALT_conditionsFinal.m took the closest of a few points of the orbit instead, without wrapping angles.
    """
    momentum = cross(position, velocity)
    h = norm(momentum)
    n = momentum / h
    eccentricity = cross(velocity, momentum) / SUN_MU - position / norm(position)
    x, y = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    direction = np.array([x, y, -(n[0] * x + n[1] * y) / n[2]])  # in the plane of the orbit
    direction = direction / norm(direction)
    radius = h**2 / SUN_MU / (1 + dot(eccentricity, direction))
    return polar_state(radius * direction, SUN_MU / h * cross(n, eccentricity + direction))
