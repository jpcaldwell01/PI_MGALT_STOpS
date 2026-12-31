"""Conversion of heliocentric states to the polar states of the solvers."""

import math

import numpy as np

from mgalt_stops.ephemeris.constants import AU
from mgalt_stops.ephemeris.state import body_state
from mgalt_stops.solvers.setup import TU, SolverSetup


def lvlh_frame(position, velocity):
    """Local vertical, local horizontal frame of a heliocentric state [km, km/s].

    Returns the rotation (radial, tangential and normal unit vectors as columns) and
    the velocity in that frame [DU/TU].
    """
    r, v = position * (1 / AU), velocity * (TU / AU)
    radial = r / np.linalg.norm(r)
    normal = np.cross(r, v) / np.linalg.norm(np.cross(r, v))
    rotation = np.stack((radial, np.cross(normal, radial), normal), axis=1)
    return rotation, np.dot(rotation.transpose(), v)


def polar_state(position, velocity):
    """Radius [DU], angle [0 to 360 deg], radial and tangential velocity [DU/TU]."""
    r = position * (1 / AU)
    angle = math.degrees(math.atan2(r[1], r[0]))
    if angle < 0:
        angle = 360 + angle
    v = lvlh_frame(position, velocity)[1]
    return np.linalg.norm(r), angle, v[0], v[1]


def planet_conditions(setup: SolverSetup, jd, body):
    """Position [km], velocity [km/s] and polar state of a planet at a Julian date."""
    position, velocity = body_state(setup.ephemeris, jd, body)
    return position, velocity, polar_state(position, velocity)
