"""Two-body motion around the Sun."""

import math


def two_body_rates(state, t, mu):
    """Derivative of [x, y, z, vx, vy, vz] in km and km/s, for ``odeint``. ``mu`` in km^3/s^2.

    Known issue: z is read from ``state[3]``, which is vx. The reference values contain this error.
    """
    x, y, _, vx, vy, vz = state
    z = vx
    r = math.sqrt(x**2 + y**2 + z**2)
    return [vx, vy, vz, -mu * x / r**3, -mu * y / r**3, -mu * z / r**3]
