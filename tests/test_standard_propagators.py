"""The integrator and the equations of motion against published solutions and conservation laws.

The problems and their sources are in ``benchmarks/standard/ode_problems.py``. The integration uses the
tolerance of the solvers. The limits below were set before the first run, and are not to be loosened.
"""

import functools
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "benchmarks" / "standard"))

import arcs  # noqa: E402
import ode_problems  # noqa: E402

REVOLUTIONS = 10
ENERGY_ERROR = 1e-9  # relative, also of the angular momentum

DETEST = {problem.name: problem for problem in ode_problems.detest_problems()}


def largest_error(state, expected):
    return np.max(np.abs(state - expected) / (1 + np.abs(expected)))


@pytest.mark.parametrize("name", DETEST)
def test_detest_problems_end_at_the_published_values(name):
    problem = DETEST[name]
    state, _ = ode_problems.solve(problem, arcs.TOLERANCE)
    assert largest_error(state, problem.expected) < 1e-8


@pytest.mark.parametrize("name", ["A1", "B1", "B5", "D3", "E2"])
def test_smaller_tolerance_gives_smaller_error(name):
    problem = DETEST[name]
    errors = [largest_error(ode_problems.solve(problem, 10.0**-digits)[0], problem.expected) for digits in (4, 7, 10)]
    assert errors[0] > errors[1] > errors[2]


def test_arenstorf_orbit_closes():
    """The orbit passes 0.006 Earth-Moon distances from the Moon, which magnifies every error."""
    problem = ode_problems.arenstorf_problem()
    state, _ = ode_problems.solve(problem, arcs.TOLERANCE)
    assert np.max(np.abs(state - problem.expected)) < 1e-6


@pytest.mark.parametrize("eccentricity", [0.0, 0.1, 0.5, 0.9, 0.99])
def test_kepler_orbits_follow_keplers_equation(eccentricity):
    problem = ode_problems.kepler_problem(eccentricity, end=20.0)
    state, _ = ode_problems.solve(problem, arcs.TOLERANCE)
    assert largest_error(state, problem.expected) < 1e-7


@pytest.mark.parametrize("eccentricity", [0.0, 0.1, 0.5, 0.9])
def test_ephemeris_propagator_follows_keplers_equation(eccentricity):
    """The two-body motion of the planets, in km and km/s, for an orbit with the size of Earth's."""
    end = arcs.fly_planet(ode_problems.kepler_start(eccentricity), 2.5)
    assert end == pytest.approx(ode_problems.kepler_state(eccentricity, 2.5), abs=1e-8)


@pytest.mark.parametrize("fly", [arcs.fly_direct, functools.partial(arcs.fly_indirect, (0.3, -0.5, 0.2))])
@pytest.mark.parametrize("direction", [1, -1])
@pytest.mark.parametrize("eccentricity", [0.0, 0.2, 0.6, 0.9])
def test_coast_arcs_conserve_energy_and_angular_momentum(fly, direction, eccentricity):
    lowest, _, _, fastest = ode_problems.kepler_start(eccentricity)
    duration = direction * REVOLUTIONS * 2 * math.pi
    end = fly(arcs.Arc(lowest, 0.0, 0.0, fastest, 1000.0), duration)

    energy = (end.v_rad**2 + end.v_tan**2) / 2 - 1 / end.radius
    assert energy == pytest.approx(-1 / 2, rel=ENERGY_ERROR)
    assert end.radius * end.v_tan == pytest.approx(lowest * fastest, rel=ENERGY_ERROR)
    assert end.mass == 1000
    # The orbit ends where it started, after a whole number of periods. An error of the energy changes
    # the period by 3/2 of it, and the angle changes fastest at the periapsis.
    late = math.radians(end.angle - direction * REVOLUTIONS * 360) / (fastest / lowest)
    assert abs(late) < 1.5 * ENERGY_ERROR * abs(duration)
