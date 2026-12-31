"""The integrator and the equations of motion against published solutions and conservation laws.

The problems and their sources are in ``benchmarks/standard/ode_problems.py``. The integration uses the
tolerance of the solvers. The limits below were set before the first run, and are not to be loosened.
"""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

from mgalt_stops.ephemeris.constants import SUN_MU
from mgalt_stops.ephemeris.two_body import propagate
from mgalt_stops.solvers import direct, indirect

sys.path.insert(0, str(Path(__file__).parents[1] / "benchmarks" / "standard"))

import ode_problems  # noqa: E402

TOLERANCE = direct.TOLERANCE
REVOLUTIONS = 10
ENERGY_ERROR = 1e-9  # relative, also of the angular momentum

DETEST = {problem.name: problem for problem in ode_problems.detest_problems()}


def largest_error(state, expected):
    return np.max(np.abs(state - expected) / (1 + np.abs(expected)))


@pytest.mark.parametrize("name", DETEST)
def test_detest_problems_end_at_the_published_values(name):
    problem = DETEST[name]
    state, _ = ode_problems.solve(problem, TOLERANCE)
    assert largest_error(state, problem.expected) < 1e-8


@pytest.mark.parametrize("name", ["A1", "B1", "B5", "D3", "E2"])
def test_smaller_tolerance_gives_smaller_error(name):
    problem = DETEST[name]
    errors = [largest_error(ode_problems.solve(problem, 10.0**-digits)[0], problem.expected) for digits in (4, 7, 10)]
    assert errors[0] > errors[1] > errors[2]


def test_arenstorf_orbit_closes():
    """The orbit passes 0.006 Earth-Moon distances from the Moon, which magnifies every error."""
    problem = ode_problems.arenstorf_problem()
    state, _ = ode_problems.solve(problem, TOLERANCE)
    assert np.max(np.abs(state - problem.expected)) < 1e-6


@pytest.mark.parametrize("eccentricity", [0.0, 0.1, 0.5, 0.9, 0.99])
def test_kepler_orbits_follow_keplers_equation(eccentricity):
    problem = ode_problems.kepler_problem(eccentricity, end=20.0)
    state, _ = ode_problems.solve(problem, TOLERANCE)
    assert largest_error(state, problem.expected) < 1e-7


@pytest.mark.parametrize("eccentricity", [0.0, 0.1, 0.5, 0.9])
def test_ephemeris_propagator_follows_keplers_equation(eccentricity):
    """The two-body motion of the planets, in km and km/s, for an orbit with the size of Earth's."""
    size = 1.496e8
    speed = math.sqrt(SUN_MU / size)
    x, y, vx, vy = ode_problems.kepler_start(eccentricity)
    end = propagate(np.array([x * size, y * size, 0, vx * speed, vy * speed, 0]), 2.5 * size / speed)
    x, y, vx, vy = ode_problems.kepler_state(eccentricity, 2.5)
    assert end[:3] / size == pytest.approx([x, y, 0], abs=1e-8)
    assert end[3:] / speed == pytest.approx([vx, vy, 0], abs=1e-8)


def coast(solver, start, duration):
    """Fly with the equations of a solver and the engine off. ``start`` is a polar state."""
    if solver == "direct":
        state = start.copy()
        solved, _ = direct._advance((1.0, 0.0, 0.6, 0.8, 0.0, 0.0), state, duration, direct.FIRST_STEP)
    else:
        costates = [0.3, -0.5, 0.2]
        state = np.append(costates, start)
        solved, _ = indirect._advance_free((1.0, 0.0, 0.0, 0.0), state, duration, indirect.FIRST_STEP)
        state = state[3:]
    assert solved
    return state


@pytest.mark.parametrize("solver", ["direct", "indirect"])
@pytest.mark.parametrize("direction", [1, -1])
@pytest.mark.parametrize("eccentricity", [0.0, 0.2, 0.6, 0.9])
def test_coast_arcs_conserve_energy_and_angular_momentum(solver, direction, eccentricity):
    x, _, _, fastest = ode_problems.kepler_start(eccentricity)
    start = np.array([x, 0.0, 0.0, fastest, 1000.0])
    duration = direction * REVOLUTIONS * 2 * math.pi
    radius, angle, v_rad, v_tan, mass = coast(solver, start, duration)

    energy = (v_rad**2 + v_tan**2) / 2 - 1 / radius
    assert energy == pytest.approx(-1 / 2, rel=ENERGY_ERROR)
    assert radius * v_tan == pytest.approx(x * fastest, rel=ENERGY_ERROR)
    assert mass == 1000
    # The orbit ends where it started, after a whole number of periods. An error of the energy changes
    # the period by 3/2 of it, and the angle changes fastest at the periapsis.
    late = math.radians(angle - direction * REVOLUTIONS * 360) / (fastest / x)
    assert abs(late) < 1.5 * ENERGY_ERROR * abs(duration)
