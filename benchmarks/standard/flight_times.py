"""Longer flight times for EVMVEJ_IN, which cannot close with its own, and for LT_STOpS_IN_SHORT.

    python benchmarks/standard/flight_times.py run       # 3 hours. Goes on where it was stopped
    python benchmarks/standard/flight_times.py report

EVMVEJ_IN never closes with its own limits, see ``default_islands.py``. LT_STOpS_IN_SHORT closes, but just so, and
always at its limit of 700 days. The limits here were found by trial runs with seeds 0 to 5 and smaller islands. These
runs test them with new seeds and the settings of the missions, both chosen before the first of them. A run is closed if
its arcs meet within the tolerances, see ``Problem.is_closed``.

The last four variants came after the results of the others, with seeds of their own. "Shortest" has limits just above
the shortest flights that a search from closed ones found. The three masses are around the largest one that closed with
the mission's own flight times in another search.

The flights of EVMVEJ_IN take almost nine years, and the tables of the planets end with 2030. So two variants launch 360
days earlier, which leaves more time. And because the route turns back towards the Sun at Mars, two of them may pass the
planets on either side.
"""

import argparse
import json
from dataclasses import replace
from datetime import timedelta
from pathlib import Path

import numpy as np
from processes import side_by_side
from tables import markdown, spread

from mgalt_stops.missions import get_mission
from mgalt_stops.optimizer import optimize
from mgalt_stops.solvers.cost import flight_time_slope

RESULTS = Path(__file__).parents[2] / "results" / "flight_times.jsonl"
WORKERS = 4
FIVE_LEGS = (540, 680), (500, 620), (480, 580), (360, 450), (900, 990)
EARLIER = (450, 620), (500, 660), (450, 650), (300, 550), (800, 1200)
# About the shortest flights that were found, with 15 days more for each leg
SHORTEST = (550, 665), (450, 561), (440, 543), (330, 438), (870, 983)
OWN = (100, 200), (78, 178), (280, 380), (43, 108), (720, 820)
MASS = 20000
SEEDS, LATER_SEEDS = range(9301, 9311), range(9401, 9411)
# Mission, limits of the flight times [days], days of the launch earlier, both sides at flybys, mass [kg], seeds
VARIANTS = {
    "LT_STOpS_IN_SHORT, own limits": ("LT_STOpS_IN_SHORT", ((500, 700),), 0, False, None, range(9301, 9331)),
    "LT_STOpS_IN_SHORT": ("LT_STOpS_IN_SHORT", ((500, 750),), 0, False, None, range(9301, 9331)),
    "EVMVEJ_IN": ("EVMVEJ_IN", FIVE_LEGS, 0, False, MASS, SEEDS),
    "EVMVEJ_IN, both sides": ("EVMVEJ_IN", FIVE_LEGS, 0, True, MASS, SEEDS),
    "EVMVEJ_IN, launch 360 days earlier": ("EVMVEJ_IN", EARLIER, 360, False, MASS, SEEDS),
    "EVMVEJ_IN, launch 360 days earlier, both sides": ("EVMVEJ_IN", EARLIER, 360, True, MASS, SEEDS),
    "EVMVEJ_IN, shortest": ("EVMVEJ_IN", SHORTEST, 0, False, MASS, LATER_SEEDS),
    "EVMVEJ_IN, own limits, 6,500 kg": ("EVMVEJ_IN", OWN, 0, False, 6500, LATER_SEEDS),
    "EVMVEJ_IN, own limits, 6,900 kg": ("EVMVEJ_IN", OWN, 0, False, 6900, LATER_SEEDS),
    "EVMVEJ_IN, own limits, 7,000 kg": ("EVMVEJ_IN", OWN, 0, False, 7000, LATER_SEEDS),
}


def build(variant):
    name, limits, earlier, both_sides, mass, _ = VARIANTS[variant]
    mission = get_mission(name)
    # LT_STOpS_IN_SHORT keeps its wanted time, because its cost counts the difference from it. The cost of EVMVEJ_IN
    # does not
    wanted = [
        days if low < days < high else (low + high) / 2
        for days, (low, high) in zip(mission.times_of_flight, limits, strict=True)
    ]
    return replace(
        mission,
        window_start=mission.window_start - timedelta(days=earlier),
        window_end=mission.window_end - timedelta(days=earlier),
        times_of_flight=wanted,
        time_margins=[(days - low, high - days) for days, (low, high) in zip(wanted, limits, strict=True)],
        both_flyby_sides=both_sides,
        thrust=replace(mission.thrust, mass=mass or mission.thrust.mass),
        parallel=False,  # the runs go side by side instead. The result is the same
    )


def gap_cost(problem, best):
    """The cost without the part for the difference from the wanted flight times."""
    late = np.diff(best.dates, axis=1).ravel() - problem.setup.times_of_flight
    return float(best.cost - np.sum((late * flight_time_slope(problem.setup)) ** 2))


def run_one(case):
    variant, seed = case
    result = optimize(build(variant), seed, lambda progress: None)
    best = result.best
    row = {"variant": variant, "seed": seed, "cost": float(best.cost), "evaluations": result.evaluations}
    row |= {"closed": result.problem.is_closed(best), "gaps": gap_cost(result.problem, best)}
    row |= {"legs": best.leg_costs.tolist(), "propellant": best.propellant, "years": best.flight_time / 365.25}
    row |= {"flight_times": np.diff(best.dates, axis=1).ravel().tolist(), "seconds": result.seconds}
    with RESULTS.open("a", encoding="utf-8") as file:
        file.write(json.dumps(row) + "\n")
    print(variant, seed, f"cost {row['cost']:.3g}", flush=True)


def read():
    return [json.loads(line) for line in RESULTS.read_text(encoding="utf-8").splitlines()] if RESULTS.exists() else []


def run():
    RESULTS.parent.mkdir(parents=True, exist_ok=True)
    done = {(row["variant"], row["seed"]) for row in read()}
    cases = [(variant, seed) for variant in VARIANTS for seed in VARIANTS[variant][-1]]
    side_by_side(run_one, [case for case in cases if case not in done], WORKERS)


def report():
    lines = []
    for variant, (_, limits, *_) in VARIANTS.items():
        rows = [row for row in read() if row["variant"] == variant]
        if not rows:
            continue
        closed = [row for row in rows if row["closed"]]
        times = np.median([row["flight_times"] for row in closed], axis=0) if closed else []
        lines.append(
            [
                variant,
                ", ".join(f"{low} to {high}" for low, high in limits),
                f"{len(closed)} of {len(rows)}",
                spread([row["gaps"] for row in rows], "{:.2g}"),
                ", ".join(f"{days:.0f}" for days in times),
                spread([row["years"] for row in closed], "{:.2f}"),
                spread([100 * row["propellant"] for row in closed], "{:.1f}%"),
            ]
        )
    header = [
        "Mission",
        "flight times allowed [days]",
        "closed",
        "cost of the gaps",
        "flight times if closed",
        "years",
        "propellant",
    ]
    print(markdown(header, lines))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["run", "report"])
    if parser.parse_args().command == "run":
        run()
    else:
        report()
