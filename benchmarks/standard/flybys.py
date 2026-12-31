"""Gravity assists from textbooks and articles, with the flyby model of the package.

    python benchmarks/standard/flybys.py

The published values and their sources are in ``tests/reference/standard/flybys.json``.
"""

import json
import math
from pathlib import Path
from typing import NamedTuple

import numpy as np
from tables import markdown

from mgalt_stops.ephemeris.constants import AU, BODIES
from mgalt_stops.missions import get_mission
from mgalt_stops.problem import build_problem
from mgalt_stops.solvers.flyby import gravity_assist

PUBLISHED = Path(__file__).parents[2] / "tests" / "reference" / "standard" / "flybys.json"
RADIUS_OF_JUPITER = 71492  # km, at the equator


class Flyby(NamedTuple):
    speed: float  # heliocentric [km/s]
    direction: float  # [deg], counterclockwise from the direction Sun to planet
    turn: float  # of the velocity relative to the planet [deg], positive counterclockwise
    relative_speed: float


def published():
    return json.loads(PUBLISHED.read_text(encoding="utf-8"))


def fly(planet, periapsis, planet_speed, speed, direction):
    """Pass a planet on a circular orbit at ``periapsis`` [km]. The other arguments are as in ``Flyby``."""
    setup = build_problem(get_mission("demo_short")).setup  # its values for the planet are replaced
    setup = setup._replace(body_mu=np.array([BODIES[planet].mu], float), min_flyby_radius=np.array([periapsis], float))
    direction = math.radians(direction)
    before = speed * np.array([math.cos(direction), math.sin(direction), 0.0])
    planet_velocity = np.array([0.0, planet_speed, 0.0])
    after, flown = gravity_assist(setup, 0, np.array([AU, 0.0, 0.0]), planet_velocity, before, 0.0, False)
    assert flown == periapsis
    arrival, departure = before - planet_velocity, after - planet_velocity
    turn = math.degrees(math.atan2(arrival[0] * departure[1] - arrival[1] * departure[0], arrival @ departure))
    return Flyby(np.linalg.norm(after), _direction(after), turn % 360, np.linalg.norm(departure))


def turn_at(planet, periapsis, relative_speed):
    """The turn alone [deg]. It does not depend on the speed of the planet, as long as that is not zero."""
    planet_speed = 10.0
    direction = math.degrees(math.atan2(planet_speed, relative_speed))
    return fly(planet, periapsis, planet_speed, math.hypot(planet_speed, relative_speed), direction).turn


def _direction(vector):
    return math.degrees(math.atan2(vector[1], vector[0]))


def periapsis_for(planet, turn, speed):
    """Radius [km] at which a planet turns a relative velocity by ``turn`` [deg], from sin(turn / 2) = 1 / e."""
    return (1 / math.sin(math.radians(turn / 2)) - 1) * BODIES[planet].mu / speed**2


def speed_at_infinity(planet_mu, distance, speed):
    return math.sqrt(speed**2 - 2 * planet_mu / distance)


def run(level):
    """The same at all levels."""
    values = published()
    pioneer, mars, jupiter = values["pioneer_10"], values["mars_probe"], values["earth_to_jupiter"]
    periapsis = periapsis_for("Jupiter", pioneer["turn"], pioneer["relative_speed"])
    after = fly("Jupiter", periapsis, pioneer["planet_speed"], pioneer["speed_before"], pioneer["direction_before"])
    probe_speed = speed_at_infinity(mars["planet_mu"], mars["distance"], mars["speed"])
    closer = turn_at("Jupiter", pioneer["published_periapsis"], pioneer["relative_speed"])
    probe = turn_at("Mars", mars["periapsis"], probe_speed)
    at_jupiter = turn_at("Jupiter", jupiter["periapsis_in_radii"] * RADIUS_OF_JUPITER, jupiter["relative_speed"])
    return [
        ("Pioneer 10 at Jupiter: speed after it [km/s]", pioneer["speed_after"], after.speed),
        ("Pioneer 10: direction after it [deg]", pioneer["direction_after"], after.direction),
        ("Pioneer 10: turn at the published periapsis [deg]", pioneer["turn"], closer),
        ("Probe at Mars: turn [deg]", mars["turn"], probe),
        ("From Earth to Jupiter: turn at its surface [deg], 'about'", jupiter["turn"], at_jupiter),
    ]


def report(results):
    rows = [[name, f"{published:g}", f"{found:.5g}"] for name, published, found in results]
    return markdown(["Flyby", "published", "found"], rows)


if __name__ == "__main__":
    print(report(run("standard")))
