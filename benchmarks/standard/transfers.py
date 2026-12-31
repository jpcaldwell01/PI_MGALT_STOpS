"""Planar low-thrust transfers with a known optimum, flown with the equations of the indirect solver.

    python benchmarks/standard/transfers.py

Units: the radius of the first orbit, its circular speed and the mass at the start are 1, and so is the
gravitational parameter. The engine is always on. Its direction follows from three costates, which only
matter up to a common factor, so one of them is fixed at the start. What is left are two costates and the
time or the radius at the end, and as many conditions for a circular orbit there. Both problems are solved
as such a system of equations, by single shooting.

The published values and their sources are in ``tests/reference/standard/transfers.json``.
"""

import json
import math
from pathlib import Path
from typing import NamedTuple

import numpy as np
from arcs import CIRCULAR, fly_indirect
from scipy.optimize import root
from tables import markdown

PUBLISHED = Path(__file__).parents[2] / "tests" / "reference" / "standard" / "transfers.json"
DIFFERENCE = 1e-7  # of the unknowns, for the derivatives of the end state


class Transfer(NamedTuple):
    time: float
    radius: float
    angle: float  # [deg]
    error: float  # the largest one of the conditions at the end


def published():
    return json.loads(PUBLISHED.read_text(encoding="utf-8"))


def minimum_time(thrust, mass_flow, radius):
    """Fastest transfer to the circular orbit with ``radius``.

    The search starts from a slow spiral: thrust along the orbit, and a speed that changes by as much as
    the engine gives.
    """
    side = -1.0 if radius > 1 else 1.0  # costate of the tangential velocity, negative to go outward

    def fly(unknowns):
        return fly_indirect((unknowns[0], side, unknowns[1]), CIRCULAR, unknowns[2], thrust, mass_flow)

    def conditions(unknowns):
        end = fly(unknowns)
        return end.radius - radius, end.v_rad, end.v_tan - 1 / math.sqrt(radius)

    unknowns, error = _solve(conditions, (0.0, side, abs(1 - 1 / math.sqrt(radius)) / thrust))
    end = fly(unknowns)
    return Transfer(float(unknowns[2]), end.radius, end.angle, error)


def maximum_radius(thrust, mass_flow, time):
    """Largest circular orbit that can be reached in ``time``."""

    def fly(unknowns):
        return fly_indirect((unknowns[0], -1.0, unknowns[1]), CIRCULAR, time, thrust, mass_flow)

    def conditions(unknowns):
        end = fly(unknowns)
        return end.v_rad, end.v_tan - 1 / math.sqrt(end.radius)

    unknowns, error = _solve(conditions, (0.0, -1.0))
    end = fly(unknowns)
    return Transfer(time, end.radius, end.angle, error)


def _solve(conditions, guess):
    result = root(conditions, guess, options={"eps": DIFFERENCE, "xtol": 1e-12})
    return result.x, float(np.max(np.abs(result.fun)))


def run(level):
    """The same at all levels, because it takes less than a second."""
    values = published()
    rows = []
    for name, transfer in values["minimum_time_constant_acceleration"]["transfers"].items():
        for acceleration, time, revolutions in transfer["rows"]:
            found = minimum_time(acceleration, 0.0, transfer["radius"])
            rows.append(
                {
                    "transfer": name,
                    "acceleration": acceleration,
                    "published": {"time": time, "revolutions": revolutions},
                    "found": {"time": found.time, "revolutions": found.angle / 360},
                }
            )
    largest = values["maximum_radius_earth_mars"]
    fastest = values["minimum_time_earth_mars"]
    bryson = maximum_radius(largest["thrust"], largest["mass_flow"], largest["time"])
    quickest = minimum_time(fastest["thrust"], fastest["mass_flow"], fastest["radius"])
    widest = maximum_radius(fastest["thrust"], fastest["mass_flow"], fastest["time_given"])
    earth_mars = [
        ("Largest radius (Bryson and Ho, by Muresan)", largest["radius"], bryson.radius),
        ("Angle of that transfer [deg]", largest["angle"], bryson.angle),
        ("Shortest time (Ahrens and others, steering rate limited)", fastest["time"], quickest.time),
        ("Largest radius (Ahrens and others, steering rate limited)", fastest["largest_radius"], widest.radius),
    ]
    return {"circle_to_circle": rows, "earth_mars": earth_mars}


def report(results):
    rows = [
        [name, f"{published:.7g}", f"{found:.7g}", f"{found - published:+.1e}"]
        for name, published, found in results["earth_mars"]
    ]
    parts = [markdown(["Earth to Mars, constant thrust", "published", "found", "difference"], rows)]
    lines = []
    transfers = results["circle_to_circle"]
    for name in dict.fromkeys(row["transfer"] for row in transfers):
        chosen = [row for row in transfers if row["transfer"] == name]
        slowest = chosen[-1]
        line = [name, len(chosen)]
        for key in ("time", "revolutions"):
            line.append(f"{chosen[0]['published'][key]:g} to {slowest['published'][key]:g}")
            line.append(f"{max(abs(row['found'][key] - row['published'][key]) for row in chosen):.1e}")
        lines.append(line)
    header = ["Fastest transfer (Quarta)", "cases", "time", "largest difference", "revolutions", "largest difference"]
    return "\n\n".join([*parts, markdown(header, lines)])


if __name__ == "__main__":
    print(report(run("standard")))
