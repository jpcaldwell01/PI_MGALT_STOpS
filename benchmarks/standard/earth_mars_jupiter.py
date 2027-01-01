"""The whole suite on Test Case 2 of the thesis: Earth to Jupiter with a flyby of Mars.

    python benchmarks/standard/earth_mars_jupiter.py --level quick

The published solutions are GALLOP's, STOUR-LTGA's and those of the first versions of STOpS, with their sources
in ``tests/reference/standard/earth_mars_jupiter.json``. Costs are not compared: they only say how well the arcs meet.

The direct solver runs twice. In the mission of the package the engine burns the same propellant at any thrust
above zero, so less thrust saves nothing. In the second variant the mass flow follows the thrust, as in GALLOP.
The cost does not know about propellant in either of them.

``quick`` takes the short presets, the others the long ones. The seeds were chosen before the first run.

The package cannot run the long presets side by side: cluster pruning lists all pairs of neighbours among 34,500
or 81,000 members, which takes 6 to 24 GB for each run. Many of them are equal. ``FrugalDBSCAN`` clusters every
place once, with the number of members there as its weight, and finds the same clusters. It replaces the one of
the package in the processes of this benchmark.
"""

import argparse
import json
import os
from dataclasses import replace
from datetime import datetime
from pathlib import Path

import numpy as np
from processes import side_by_side
from sklearn.cluster import DBSCAN
from tables import markdown, spread

from mgalt_stops.ephemeris.dates import from_jd, to_jd
from mgalt_stops.islands import pruning
from mgalt_stops.missions import get_mission
from mgalt_stops.optimizer import optimize
from mgalt_stops.solvers.setup import AU, TU

PUBLISHED = Path(__file__).parents[2] / "tests" / "reference" / "standard" / "earth_mars_jupiter.json"
VARIANTS = {
    "direct": "MGALT_STOpS_T2_DIR",
    "direct, flow follows thrust": "MGALT_STOpS_T2_DIR",
    "indirect": "MGALT_STOpS_T2_IN",
}
FIRST_SEED = 3001
ISLANDS = ["DE", "GA", "PSO", "MBH"]  # those of the results in the README, whatever the missions have now
LEVELS = {"quick": ("SHORT", 10), "standard": ("LONG", 10), "full": ("LONG", 30)}  # presets and number of seeds
THESIS_LIMIT = 10_000  # the cost below which the thesis calls a solution good


MOST_WORKERS = {"SHORT": 16, "LONG": 6}  # a long run still takes up to 3 GB


class FrugalDBSCAN:
    def __init__(self, **options):
        self.model = DBSCAN(**options)

    def fit(self, points):
        places, place, counts = np.unique(points, axis=0, return_inverse=True, return_counts=True)
        self.labels_ = self.model.fit(places, sample_weight=counts).labels_[place.ravel()]
        return self


def published():
    return json.loads(PUBLISHED.read_text(encoding="utf-8"))["earth_mars_jupiter"]


def build(variant, length):
    mission = get_mission(f"{VARIANTS[variant]}_{length}")
    if variant.endswith("follows thrust"):
        thrust = replace(mission.thrust, mass_flow_method="equation", mass_flow=None)
        mission = replace(mission, thrust=thrust)
    islands = replace(mission.islands, algorithms=ISLANDS)
    return replace(mission, parallel=False, islands=islands)  # the runs go side by side. The result is the same


def run(level):
    length, seeds = LEVELS[level]
    cases = [(variant, length, seed) for seed in range(FIRST_SEED, FIRST_SEED + seeds) for variant in VARIANTS]
    workers = min(MOST_WORKERS[length], max(1, (os.cpu_count() or 1) // 2))
    return {"presets": length, "rows": side_by_side(run_one, cases, workers)}


def run_one(case):
    """For a process of its own, because it replaces a part of the package."""
    pruning.DBSCAN = FrugalDBSCAN
    variant, length, seed = case
    result = optimize(build(variant, length), seed=seed, on_progress=lambda progress: None)
    best, mission = result.best, result.problem.mission
    row = {"variant": variant, "seed": seed, "cost": best.cost, "seconds": result.seconds}
    row["evaluations"] = result.evaluations
    if best.dates is None:  # not even the best member could be integrated
        return row
    gaps = np.abs(best.forward_end - best.backward_end)
    turns = ((best.forward_end - best.backward_end)[:, 1] + 180) % 360 - 180  # the short way around
    (departure, flyby), (_, arrival) = best.dates
    return (
        row
        | {
            "departure": departure,
            "flyby": flyby,
            "arrival": arrival,
            "years": (arrival - departure) / 365.25,
            "propellant": 1 - best.backward_start[-1, 4] / mission.thrust.mass,
            "gap_radius": float(gaps[:, 0].max()),  # AU
            "gap_angle": float(np.abs(turns).max()),  # deg
            "gap_velocity": float(gaps[:, 2:4].max() * AU / TU),  # km/s
            "member": best.member.tolist(),
        }
    )


def day(jd):
    return from_jd(jd).strftime("%Y-%m-%d")


def dates_spread(values):
    low, middle, high = np.percentile(values, [25, 50, 75])
    return f"{day(middle)} ({day(low)} to {day(high)})"


def _julian(text):
    return to_jd(datetime.fromisoformat(text))


def report(results):
    lines = []
    for name, solution in published()["solutions"].items():
        departure = _julian(solution["departure"])
        if "flight_days" in solution:
            flyby = departure + solution["flight_days"][0]
            arrival = flyby + solution["flight_days"][1]
        else:
            flyby, arrival = _julian(solution["flyby"]), _julian(solution["arrival"])
        years, propellant = solution["years"], solution["propellant"]
        lines.append([name, day(departure), day(flyby), day(arrival), f"{years:.2f}", f"{100 * propellant:.1f}%"])
    rows = [row for row in results["rows"] if "departure" in row]
    for variant in VARIANTS:
        chosen = [row for row in rows if row["variant"] == variant]
        lines.append(
            [
                f"**{variant}**, {len(chosen)} seeds",
                *[dates_spread([row[key] for row in chosen]) for key in ("departure", "flyby", "arrival")],
                spread([row["years"] for row in chosen], "{:.2f}"),
                spread([100 * row["propellant"] for row in chosen], "{:.1f}%"),
            ]
        )
    parts = [
        f"Medians with quartiles, {results['presets'].lower()} presets:",
        markdown(["Solution", "launch", "Mars", "Jupiter", "years", "propellant"], lines),
        "How well the arcs meet, as the largest gap at the match points of both legs:",
    ]
    lines = []
    for variant in VARIANTS:
        chosen = [row for row in results["rows"] if row["variant"] == variant]
        found = [row for row in chosen if "departure" in row]
        lines.append(
            [
                variant,
                spread([row["cost"] for row in chosen], "{:,.0f}"),
                f"{sum(row['cost'] < THESIS_LIMIT for row in chosen)} of {len(chosen)}",
                spread([row["gap_radius"] for row in found], "{:.4f}"),
                spread([row["gap_angle"] for row in found], "{:.2f}"),
                spread([row["gap_velocity"] for row in found], "{:.3f}"),
                spread([row["seconds"] for row in chosen], "{:.0f}"),
            ]
        )
    header = ["Variant", "cost", f"below {THESIS_LIMIT:,}", "radius [AU]", "angle [deg]", "velocity [km/s]", "time [s]"]
    return "\n\n".join([*parts, markdown(header, lines)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--level", choices=LEVELS, default="quick")
    print(report(run(parser.parse_args().level)))
