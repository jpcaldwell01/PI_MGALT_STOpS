"""Initial value problems with known solutions, for the integrator of the package.

- The 25 non-stiff DETEST problems A1 to E5: T. E. Hull, W. H. Enright, B. M. Fellen and
  A. E. Sedgwick, Comparing numerical methods for ordinary differential equations, SIAM Journal on
  Numerical Analysis 9 (1972) 603-637. Equations, start and end values as given by John Burkardt, TEST_ODE,
  https://people.sc.fsu.edu/~jburkardt/f_src/test_ode/test_ode.f90 (problems 1 to 25).
- The Arenstorf orbit, a closed orbit around Earth and Moon: constants from John Burkardt,
  https://people.sc.fsu.edu/~jburkardt/py_src/arenstorf_ode/arenstorf_ode.py, the same as in
  https://pymgrit.github.io/pymgrit/applications/arenstorf_orbit.html (after Gander and Hairer 2008).
- Kepler orbits of any eccentricity: the DETEST problems D1 to D5 are such orbits, solved at any time
  by Kepler's equation.

All problems share one compiled function, because the integrator is compiled again for every set of
equations. The integrator only takes equations that do not depend on time, so time is added as the
last variable. It also does not count function calls, so the equations count them.
"""

import json
import math
from pathlib import Path
from typing import NamedTuple

import numpy as np

from mgalt_stops.numerics.compiled import compiled, generic
from mgalt_stops.numerics.integrator import integrate, no_exit

PUBLISHED = Path(__file__).parents[2] / "tests" / "reference" / "standard" / "detest.json"
DETEST = [group + number for group in "ABCDE" for number in "12345"]
ARENSTORF = len(DETEST)
KEPLER = DETEST.index("D1")

ARENSTORF_MOON = 0.012277471  # share of the mass
ARENSTORF_START = (0.994, 0.0, 0.0, -2.00158510637908252240537862224)
ARENSTORF_PERIOD = 17.0652165601579625588917206249

# Problem C5, the outer planets: gravity constant, mass of the Sun, masses of the planets
GRAVITY, SUN = 2.95912208286, 1.00000597682
PLANETS = (0.954786104043e-3, 0.285583733151e-3, 0.437273164546e-4, 0.517759138449e-4, 0.277777777778e-5)

FIRST_STEP = 0.1  # as in the solvers of the package


class OdeProblem(NamedTuple):
    name: str
    equations: int  # number of the equations in ``_derivative``
    start: np.ndarray
    end: float  # all problems start at time 0
    expected: np.ndarray


def detest_problems():
    published = json.loads(PUBLISHED.read_text(encoding="utf-8"))["problems"]
    problems = []
    for name in DETEST:
        entry = published[name]
        start = entry["start"] if "start" in entry else kepler_start(entry["eccentricity"])
        problems.append(
            OdeProblem(name, DETEST.index(name), np.array(start, float), entry["end"], np.array(entry["expected"]))
        )
    return problems


def arenstorf_problem():
    start = np.array(ARENSTORF_START)
    return OdeProblem("Arenstorf", ARENSTORF, start, ARENSTORF_PERIOD, start)


def kepler_problem(eccentricity, end):
    """Orbit with semi-major axis 1 and period 2 pi, from periapsis."""
    start = np.array(kepler_start(eccentricity))
    return OdeProblem(f"Kepler e={eccentricity:g}", KEPLER, start, end, kepler_state(eccentricity, end))


def kepler_start(eccentricity):
    return [1 - eccentricity, 0.0, 0.0, math.sqrt((1 + eccentricity) / (1 - eccentricity))]


def kepler_state(eccentricity, time):
    """Position and velocity from Kepler's equation, E - e sin(E) = t, by bisection."""
    mean = math.remainder(time, 2 * math.pi)
    low, high = -math.pi, math.pi
    for _ in range(80):
        middle = (low + high) / 2
        if middle - eccentricity * math.sin(middle) < mean:
            low = middle
        else:
            high = middle
    anomaly = (low + high) / 2
    minor = math.sqrt(1 - eccentricity**2)
    rate = 1 / (1 - eccentricity * math.cos(anomaly))
    return np.array(
        [
            math.cos(anomaly) - eccentricity,
            minor * math.sin(anomaly),
            -math.sin(anomaly) * rate,
            minor * math.cos(anomaly) * rate,
        ]
    )


def solve(problem, tolerance):
    """Integrate with the package. Returns the state at the end and the number of function calls."""
    state = np.append(problem.start, 0.0)
    calls = np.zeros(1, np.int64)
    if not _solve(problem.equations, calls, state, problem.end, tolerance):
        raise RuntimeError(f"The integration of {problem.name} failed at tolerance {tolerance:g}.")
    return state[:-1], int(calls[0])


@compiled
def _solve(equations, calls, state, end, tolerance):
    solved, _, _ = integrate(_rates, no_exit, (equations, calls), state, end, FIRST_STEP, tolerance)
    return solved


@generic
def _rates(state, constants, derivative):
    equations, calls = constants
    calls[0] += 1
    derivative[-1] = 1.0
    _derivative(equations, state[-1], state[:-1], derivative[:-1])


@compiled
def derivative(equations, time, y):
    """The same equations for the integrators of SciPy."""
    dy = np.empty(len(y))
    _derivative(equations, time, y, dy)
    return dy


@compiled
def _derivative(equations, t, y, dy):
    if equations < 5:
        _single_equation(equations, t, y, dy)
    elif equations < 10:
        _small_system(equations - 5, y, dy)
    elif equations < 14:
        _chain(equations - 10, y, dy)
    elif equations == 14:
        _outer_planets(y, dy)
    elif equations < 20:
        cube = math.sqrt(y[0] ** 2 + y[1] ** 2) ** 3
        dy[0], dy[1] = y[2], y[3]
        dy[2], dy[3] = -y[0] / cube, -y[1] / cube
    elif equations < 25:
        _second_order(equations - 20, t, y, dy)
    else:
        _arenstorf(y, dy)


@compiled
def _single_equation(number, t, y, dy):
    if number == 0:
        dy[0] = -y[0]
    elif number == 1:
        dy[0] = -0.5 * y[0] ** 3
    elif number == 2:
        dy[0] = y[0] * math.cos(t)
    elif number == 3:
        dy[0] = y[0] * (20 - y[0]) / 80
    else:
        dy[0] = (y[0] - t) / (y[0] + t)


@compiled
def _small_system(number, y, dy):
    if number == 0:
        dy[0] = 2 * y[0] * (1 - y[1])
        dy[1] = -y[1] * (1 - y[0])
    elif number == 1:
        dy[0] = -y[0] + y[1]
        dy[1] = y[0] - 2 * y[1] + y[2]
        dy[2] = y[1] - y[2]
    elif number == 2:
        dy[0] = -y[0]
        dy[1] = y[0] - y[1] ** 2
        dy[2] = y[1] ** 2
    elif number == 3:
        norm = math.sqrt(y[0] ** 2 + y[1] ** 2)
        dy[0] = -y[1] - y[0] * y[2] / norm
        dy[1] = y[0] - y[1] * y[2] / norm
        dy[2] = y[0] / norm
    else:
        dy[0] = y[1] * y[2]
        dy[1] = -y[0] * y[2]
        dy[2] = -0.51 * y[0] * y[1]


@compiled
def _chain(number, y, dy):
    """C1 to C4: every variable only depends on its neighbours."""
    last = len(y) - 1
    if number < 2:
        dy[0] = -y[0]
        for i in range(1, last):
            dy[i] = y[i - 1] - y[i] if number == 0 else i * y[i - 1] - (i + 1) * y[i]
        dy[last] = y[last - 1] if number == 0 else last * y[last - 1]
    else:
        dy[0] = -2 * y[0] + y[1]
        for i in range(1, last):
            dy[i] = y[i - 1] - 2 * y[i] + y[i + 1]
        dy[last] = y[last - 1] - 2 * y[last]


@compiled
def _outer_planets(y, dy):
    """C5: Jupiter, Saturn, Uranus, Neptune and Pluto around the Sun. 15 coordinates, 15 velocities."""
    for i in range(5):
        own = y[3 * i : 3 * i + 3]
        own_cube = _distance_cubed(own[0], own[1], own[2])
        for axis in range(3):
            pull = -(SUN + PLANETS[i]) * own[axis] / own_cube
            for j in range(5):
                if j != i:
                    other = y[3 * j : 3 * j + 3]
                    gap_cube = _distance_cubed(own[0] - other[0], own[1] - other[1], own[2] - other[2])
                    other_cube = _distance_cubed(other[0], other[1], other[2])
                    pull += PLANETS[j] * ((other[axis] - own[axis]) / gap_cube - other[axis] / other_cube)
            dy[3 * i + axis] = y[15 + 3 * i + axis]
            dy[15 + 3 * i + axis] = GRAVITY * pull


@compiled
def _distance_cubed(x, y, z):
    return math.sqrt(x**2 + y**2 + z**2) ** 3


@compiled
def _second_order(number, t, y, dy):
    dy[0] = y[1]
    if number == 0:
        dy[1] = -(1 - 0.25 / (t + 1) ** 2) * y[0] - y[1] / (t + 1)
    elif number == 1:
        dy[1] = (1 - y[0] ** 2) * y[1] - y[0]
    elif number == 2:
        dy[1] = y[0] ** 3 / 6 - y[0] + 2 * math.sin(2.78535 * t)
    elif number == 3:
        dy[1] = 0.032 - 0.4 * y[1] ** 2
    else:
        dy[1] = math.sqrt(1 + y[1] ** 2) / (25 - t)


@compiled
def _arenstorf(y, dy):
    """Rotating frame, Earth at (-moon, 0) and Moon at (1 - moon, 0)."""
    moon, earth = ARENSTORF_MOON, 1 - ARENSTORF_MOON
    to_earth = math.sqrt((y[0] + moon) ** 2 + y[1] ** 2) ** 3
    to_moon = math.sqrt((y[0] - earth) ** 2 + y[1] ** 2) ** 3
    dy[0], dy[1] = y[2], y[3]
    dy[2] = y[0] + 2 * y[3] - earth * (y[0] + moon) / to_earth - moon * (y[0] - earth) / to_moon
    dy[3] = y[1] - 2 * y[2] - earth * y[1] / to_earth - moon * y[1] / to_moon
