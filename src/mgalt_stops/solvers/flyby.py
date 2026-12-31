"""Arrival at a flyby planet and the gravity assist there."""
import math

import numpy as np

from mgalt_stops.ephemeris.constants import SUN_MU
from mgalt_stops.ephemeris.state import body_state
from mgalt_stops.solvers.conditions import polar_state
from mgalt_stops.solvers.setup import TU, SolverSetup


def limit_controls(x, y, step):
    """Shrink both controls in steps until they lie in the unit circle."""
    while np.linalg.norm([x, y]) > 1:
        x = x - step if x > 0 else x + step
        y = y - step if y > 0 else y + step
    return x, y


def arrival_conditions(setup: SolverSetup, jd, body, duration, mass, duty_cycle, controls):
    """Spacecraft at the centre of a flyby planet, with its velocity changed by the engine.

    The largest velocity change follows Englander, Automated Solutions (2), for a leg of
    ``duration`` [TU] with an engine that is on for the share ``duty_cycle``. ``controls``
    are the parts of it added to the planet's velocity in x and y.

    Returns the planet's position [km], velocity [km/s], the polar state, the limited
    controls and the spacecraft's heliocentric velocity [km/s].
    """
    position, velocity = body_state(setup.ephemeris, jd, body)
    dv_max = duty_cycle * setup.thrust * (duration * TU) / mass / 1000      # km/s
    x, y = limit_controls(*controls, setup.control_step)
    v_spacecraft = np.array([velocity[0] + x * dv_max, velocity[1] + y * dv_max, velocity[2]])
    return position, velocity, polar_state(position, v_spacecraft), (x, y), v_spacecraft


def gravity_assist(setup: SolverSetup, body, position, velocity, v_in, coefficient):
    """Heliocentric velocity after a flyby [km/s] and its periapsis radius [km].

    ``coefficient`` from 0 to 1 places the periapsis between the lowest allowed radius and
    the sphere of influence. The numbers in the comments are equations in Curtis, Orbital
    Mechanics for Engineering Students.
    """
    mu, lowest = setup.body_mu[body], setup.min_flyby_radius[body]
    speed_in, speed_planet = np.linalg.norm(v_in), np.linalg.norm(velocity)

    along = velocity / speed_planet                                         # 8.75
    to_sun = -position / np.linalg.norm(position)
    cos_alpha = np.dot(v_in, velocity) / (speed_in * speed_planet)          # 8.76
    if abs(cos_alpha) > 1:
        # Known issue: rounding does this when the controls are zero, and it ends the run.
        raise ZeroDivisionError(f"no flyby angle: the cosine is {cos_alpha!r}")
    alpha = math.acos(cos_alpha)

    v_infinity = np.linalg.norm(v_in - velocity)                            # 8.72
    circular_speed = math.sqrt(SUN_MU / np.linalg.norm(position))           # 8.79
    phi_in = math.atan2(speed_in * math.sin(alpha), speed_in * math.cos(alpha) - circular_speed)    # 8.81, 8.84
    if phi_in < 0:
        phi_in = 2 * math.pi + phi_in

    periapsis = coefficient * (setup.soi_radius[body] - lowest) + lowest
    excess_speed = abs(speed_in - speed_planet)                             # 8.50, 8.51
    turn = 2 * math.asin(1 / (1 + periapsis * excess_speed**2 / mu))        # 8.54
    phi_out = phi_in + turn                                                 # 8.85
    v_out = v_infinity * math.cos(phi_out) * along + v_infinity * math.sin(phi_out) * to_sun        # 8.86
    return velocity + v_out, periapsis                                      # 8.87
