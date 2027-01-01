"""The planar problems of ESA's TOPS benchmark, flown with the equations of the direct solver.

    python benchmarks/standard/tops.py

Two fixed points, a fixed time, and as much mass as possible at the end. As in the direct solver, a leg has
segments with a constant thrust and thrust angle, half of them flown forward and half backward. SciPy's SLSQP
closes the gap in the middle, from random starting points. This tests the equations and the segments, not the
islands: their cost does not know about mass.

In 'mee P8' the thrust keeps its angle from the local horizontal during a segment, as in the package, so the
results can be compared exactly. In the 'twobody' problems it keeps its direction in space. There the results
differ, and less so the more segments there are. The published masses are the best of 128 starts for each of
several solvers and settings.

With many segments the random starts end in local optima: for 'twobody P4' the best of 64 falls from 20 to 40
segments, though 40 can fly everything that 20 can. So each seed also refines its solution: every segment is cut
into two equal ones, and the search goes on from there. This was added after the first results. Both are reported.

The definitions and the published masses are in ``tests/reference/standard/tops.json``, with their source.
"""

import argparse
import json
import math
from pathlib import Path
from typing import NamedTuple

import numpy as np
from arcs import Arc, fly_direct
from processes import side_by_side
from scipy.optimize import minimize
from tables import markdown, spread

PUBLISHED = Path(__file__).parents[2] / "tests" / "reference" / "standard" / "tops.json"
FIRST_SEED = 4001
LEVELS = {"quick": ((10,), 10), "standard": ((10, 20, 40), 64), "full": ((10, 20, 40), 128)}  # segments, seeds
LARGEST_GAP = 1e-7  # as in TOPS


def published():
    return json.loads(PUBLISHED.read_text(encoding="utf-8"))["problems"]


class Scaled(NamedTuple):
    """In units in which the gravity, the radius at the start and the mass at the start are 1."""

    start: Arc
    end: Arc
    thrust: float
    exhaust_speed: float
    time: float
    counts_revolutions: bool  # in the angle at the end


def scaled(problem):
    counts_revolutions = problem["states"] == "equinoctial"
    polar = _from_equinoctial if counts_revolutions else _from_position
    start, end = (polar(problem[key], problem["gravity"]) for key in ("start", "end"))
    length = start[0]
    speed = math.sqrt(problem["gravity"] / length)
    acceleration = speed**2 / length
    return Scaled(
        *(Arc(radius / length, angle, rad / speed, tan / speed, 1.0) for radius, angle, rad, tan in (start, end)),
        problem["thrust"] / problem["start_mass"] / acceleration,
        problem["exhaust_speed"] / speed,
        problem["time"] * speed / length,
        counts_revolutions,
    )


def _from_position(state, gravity):
    x, y, _, vx, vy, _ = state
    radius = math.hypot(x, y)
    return radius, math.degrees(math.atan2(y, x)), (x * vx + y * vy) / radius, (x * vy - y * vx) / radius


def _from_equinoctial(state, gravity):
    """For an orbit in the reference plane, where h and k are 0."""
    p, f, g, _, _, longitude = state
    share = 1 + f * math.cos(longitude) + g * math.sin(longitude)
    speed = math.sqrt(gravity / p)
    v_rad = speed * (f * math.sin(longitude) - g * math.cos(longitude))
    return p / share, math.degrees(longitude), v_rad, speed * share


def random_start(segments, rng):
    """The final mass, then throttle and thrust angle of each segment."""
    controls = np.column_stack((rng.random(segments), rng.uniform(-math.pi, math.pi, segments)))
    return np.concatenate(([rng.uniform(0.5, 1)], controls.ravel()))


def refined(unknowns):
    """The same flight with twice as many segments."""
    return np.concatenate((unknowns[:1], np.repeat(unknowns[1:].reshape(-1, 2), 2, axis=0).ravel()))


def maximum_mass(problem, start):
    """The unknowns with the largest final mass near ``start``, and the gap in the middle."""
    problem = scaled(problem)
    segments = len(start) // 2
    half, step = segments // 2, problem.time / segments

    def fly(start, controls, time):
        for throttle, angle in controls:
            thrust = throttle * problem.thrust
            start = fly_direct(start, time, thrust, math.degrees(angle), thrust / problem.exhaust_speed)
        return np.array(start)

    def gap(unknowns):
        controls = unknowns[1:].reshape(-1, 2)
        forward = fly(problem.start, controls[:half], step)
        backward = fly(problem.end._replace(mass=unknowns[0]), controls[half:][::-1], -step)
        difference = forward - backward
        if not problem.counts_revolutions:
            difference[1] = (difference[1] + 180) % 360 - 180
        difference[1] = math.radians(difference[1])
        return difference

    gradient = np.zeros(1 + 2 * segments)
    gradient[0] = -1
    result = minimize(
        lambda unknowns: -unknowns[0],
        start,
        jac=lambda unknowns: gradient,
        method="SLSQP",
        bounds=[(0.2, 1), *[(0, 1), (-10, 10)] * segments],
        constraints={"type": "eq", "fun": gap},
        options={"maxiter": 500, "ftol": 1e-9},
    )
    return result.x, float(np.max(np.abs(gap(result.x))))


def run(level):
    counts, seeds = LEVELS[level]
    cases = [(name, counts, seed) for name in published() for seed in range(FIRST_SEED, FIRST_SEED + seeds)]
    return [row for rows in side_by_side(run_one, cases) for row in rows]


def run_one(case):
    """One seed, for each number of segments from a random start and from the solution with half as many."""
    name, counts, seed = case
    problem = published()[name]
    rows, best = [], None
    for segments in counts:
        starts = {"random": random_start(segments, np.random.default_rng(seed))}
        if best is not None:
            starts["refined"] = refined(best)
        best = None
        for kind, start in starts.items():
            unknowns, gap = maximum_mass(problem, start)
            mass = float(unknowns[0])
            rows.append({"problem": name, "segments": segments, "seed": seed, "start": kind, "mass": mass, "gap": gap})
            if gap <= LARGEST_GAP and (best is None or mass > best[0]):
                best = unknowns
    return rows


def report(rows):
    lines = []
    for name, problem in published().items():
        for segments in dict.fromkeys(row["segments"] for row in rows):
            line = [name, segments, f"{problem['mass'][str(segments)]:.5f}"]
            for kind in ("random", "refined"):
                key = (name, segments, kind)
                chosen = [row for row in rows if (row["problem"], row["segments"], row["start"]) == key]
                masses = [row["mass"] for row in chosen if row["gap"] <= LARGEST_GAP]
                line += [f"{max(masses):.5f}", spread(masses, "{:.5f}")] if masses else ["-", "-"]
                line.append(f"{len(masses)} of {len(chosen)}" if chosen else "-")
            lines.append(line)
    found = ["best", "median", "closed the gap"]
    header = [*(f"random start: {name}" for name in found), *(f"refined: {name}" for name in found)]
    return markdown(["Problem", "segments", "published best", *header], lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--level", choices=LEVELS, default="standard")
    print(report(run(parser.parse_args().level)))
