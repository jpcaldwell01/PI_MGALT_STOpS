"""Whether a trajectory passes through the sphere of influence of its target.

From SOIIntersectCheck.m, SOIIntersectLocation.m and linearInterpolation.m. As there, time plays no part: the
sphere stays where the planet is at the arrival, and the trajectory may pass there earlier. The originals
missed paths with constant x, returned where a path leaves the sphere instead of where it enters if both
happened between two points, and took the tangential velocity for an angle.
"""

import math

import numpy as np

from mgalt_stops.numerics.compiled import compiled


@compiled
def first_entry(path, x, y, radius):
    """First point of a path inside a circle around (x, y), with straight lines between the points of the path.

    ``path`` (points, 4) has positions and velocities. Returns whether there is such a point, and its
    position and velocity, interpolated between the two points around it.
    """
    for i in range(len(path)):
        from_x, from_y = path[i, 0] - x, path[i, 1] - y
        beyond = from_x**2 + from_y**2 - radius**2
        if beyond <= 0:
            return True, path[i].copy()  # only the first point of the path can be inside already
        if i == len(path) - 1:
            break
        # |from + share * step| = radius
        step_x, step_y = path[i + 1, 0] - path[i, 0], path[i + 1, 1] - path[i, 1]
        length, approach = step_x**2 + step_y**2, from_x * step_x + from_y * step_y
        root = approach**2 - length * beyond
        if length > 0 and root >= 0:
            share = (-approach - math.sqrt(root)) / length
            if 0 <= share <= 1:
                return True, path[i] + share * (path[i + 1] - path[i])
    return False, np.full(4, np.nan)


@compiled
def cartesian_path(states):
    """Heliocentric x, y [DU], vx, vy [DU/TU] of states [radius, angle in deg, radial and tangential velocity]."""
    path = np.empty((len(states), 4))
    for i in range(len(states)):
        angle = math.radians(states[i, 1])
        x, y = math.cos(angle), math.sin(angle)
        radius, v_rad, v_tan = states[i, 0], states[i, 2], states[i, 3]
        path[i] = np.array([radius * x, radius * y, v_rad * x - v_tan * y, v_rad * y + v_tan * x])
    return path


@compiled
def enters_sphere(states, target, radius):
    """Whether a trajectory comes within ``radius`` [DU] of a target. All states as in ``cartesian_path``."""
    angle = math.radians(target[1])
    path = cartesian_path(states)
    return first_entry(path, target[0] * math.cos(angle), target[0] * math.sin(angle), radius)[0]
