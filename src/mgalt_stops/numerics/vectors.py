"""Products of vectors in space. In compiled code these are faster than numpy's and need no BLAS library."""

import math

import numpy as np

from mgalt_stops.numerics.compiled import compiled


@compiled
def dot(a, b):
    """Scalar product of two vectors."""
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


@compiled
def norm(a):
    """Length of a vector."""
    return math.sqrt(dot(a, a))


@compiled
def cross(a, b):
    """Vector product of two vectors."""
    return np.array([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])
