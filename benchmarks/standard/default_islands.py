"""The islands of the missions with LM in place of MBH, and with blending in GA too.

    python benchmarks/standard/default_islands.py run short    # 45 minutes
    python benchmarks/standard/default_islands.py run long     # 2 to 3 hours. Goes on where it was stopped
    python benchmarks/standard/default_islands.py report

``old`` has the islands DE, GA, PSO and MBH, ``new`` has LM in place of MBH, and ``blend`` is ``new`` with the mating
method 'blending' in GA. All else is as in the mission, so the sets do not use the same number of evaluations. ``large``
is ``new`` with the larger LM, only for the short missions on which ``new`` leaves seeds open.

Runs go one after the other, and the sets take turns, so that their times can be compared. A mission that is parallel
gets four threads.

Decided before the first run: seeds, missions, sets and tests. A run is closed if its arcs meet within the tolerances,
see ``Problem.is_closed``. Below that, the cost is noise. So the sets are compared seed by seed in two ways: by the
seeds that only one of them closes (exact McNemar test), and by the cost where that of closed runs counts as 1
(signed-rank test).

At first a run counted as closed at a cost of at most 1. That is the same for most missions, but the cost of the LT
missions also counts the difference from the wanted flight time. This was corrected after the results were seen.

The results of 2027-01-01 are in ``README.md``.
"""

import argparse
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
from island_settings import p_value
from scipy.stats import binomtest, wilcoxon
from tables import markdown, spread

from mgalt_stops.missions import get_mission
from mgalt_stops.optimizer import optimize
from mgalt_stops.presets import LM
from mgalt_stops.problem import evaluate_with_trajectory

RESULTS = Path(__file__).parents[2] / "results" / "default_islands.jsonl"
THREADS = 4
OLD, NEW, BLEND, LARGE = "old", "new", "blend", "large"
SHORT = (
    "custom",
    "demo_short",
    "MGALT_STOpS_T2_DIR_SHORT",
    "LT_STOpS_IN_SHORT",
    "LT_STOpS_DIR_SHORT",
    "LT_STOpS_DIR_SOLAR",
)
LONG = ("MGALT_STOpS_T2_IN_LONG", "MGALT_STOpS_T2_DIR_LONG", "EVMVEJ_IN")
LENGTHS = {"short": (SHORT, range(9201, 9231)), "long": (LONG, range(9201, 9209))}


def build(name, islands):
    mission = get_mission(name)
    algorithms = ["DE", "GA", "PSO", "MBH" if islands == OLD else "LM"]
    return replace(
        mission,
        workers=THREADS,
        islands=replace(mission.islands, algorithms=algorithms),
        ga=replace(mission.ga, mating_method="blending" if islands == BLEND else "random_crossover"),
        lm=LM["40_200" if name in LONG or islands == LARGE else "20_40"],
    )


def run_once(name, islands, seed):
    mission = build(name, islands)
    result = optimize(mission, seed, lambda progress: None)
    until_closed, used = None, 0
    for island in (island for migration in result.islands for island in migration):
        used += island.evaluations
        if until_closed is None and result.problem.is_closed(
            evaluate_with_trajectory(result.problem, island.members[0])
        ):
            until_closed = used
    last = result.islands[-1]
    return {
        "cost": float(result.best.cost),
        "closed": result.problem.is_closed(result.best),
        "evaluations": result.evaluations,
        "seconds": result.seconds,
        "propellant": float(result.best.propellant),
        "until_closed": until_closed,  # evaluations up to the end of the first island whose best member is closed
        "winner": mission.islands.algorithms[int(np.argmin([island.costs[0] for island in last]))],
    }


def read():
    return [json.loads(line) for line in RESULTS.read_text(encoding="utf-8").splitlines()] if RESULTS.exists() else []


def run(length, missions):
    names, seeds = LENGTHS[length]
    RESULTS.parent.mkdir(parents=True, exist_ok=True)
    for name in missions or names:
        sets = [OLD, NEW, BLEND]
        run_all(name, sets, seeds)
        if length == "short" and any(
            not row["closed"] for row in read() if (row["mission"], row["islands"]) == (name, NEW)
        ):
            run_all(name, [LARGE], seeds)


def run_all(name, sets, seeds):
    done = {(row["mission"], row["islands"], row["seed"]) for row in read()}
    left = [(seed, islands) for seed in seeds for islands in sets if (name, islands, seed) not in done]
    if left and name in SHORT:  # compile or load everything before the clock starts
        for islands in sets:
            run_once(name, islands, 0)
    for seed, islands in left:
        row = {"mission": name, "islands": islands, "seed": seed} | run_once(name, islands, seed)
        with RESULTS.open("a", encoding="utf-8") as file:
            file.write(json.dumps(row) + "\n")
        print(name, islands, seed, f"cost {row['cost']:.3g}, {row['seconds']:.1f} s", flush=True)


def compare(runs, reference):
    """Both sets as {seed: row}: seeds that only one of them closes, and the p-values of both tests."""
    seeds = sorted(runs.keys() & reference.keys())
    costs = np.array([[of[seed]["cost"] for of in (runs, reference)] for seed in seeds])
    closed = np.array([[of[seed]["closed"] for of in (runs, reference)] for seed in seeds])
    gained, lost = int(np.sum(closed[:, 0] & ~closed[:, 1])), int(np.sum(closed[:, 1] & ~closed[:, 0]))
    difference = np.diff(np.log(np.where(closed, 1, np.maximum(costs, 1))), axis=1)
    return (
        gained,
        lost,
        binomtest(gained, gained + lost).pvalue if gained + lost else 1.0,
        float(wilcoxon(difference.ravel()).pvalue) if np.any(difference) else 1.0,
    )


def report():
    by_key = {}
    for row in read():
        by_key.setdefault(row["mission"], {}).setdefault(row["islands"], {})[row["seed"]] = row
    table, tests = [], []
    for name, sets in by_key.items():
        for islands, runs in sets.items():
            rows = list(runs.values())
            closed = [row for row in rows if row["closed"]]
            winners = [row["winner"] for row in rows]
            table.append(
                [
                    name,
                    islands,
                    f"{len(closed)} of {len(rows)}",
                    spread([row["cost"] for row in rows], "{:.2g}"),
                    f"{max(row['cost'] for row in rows):.2g}",
                    spread([row["evaluations"] for row in rows], "{:,.0f}"),
                    spread([row["until_closed"] for row in rows], "{:,.0f}"),
                    spread([row["seconds"] for row in rows], "{:.1f}"),
                    spread([100 * row["propellant"] for row in closed], "{:.1f}%"),
                    ", ".join(f"{one} {winners.count(one)}" for one in sorted(set(winners), key=winners.count)[::-1]),
                ]
            )
        for islands, reference in ((NEW, OLD), (BLEND, NEW), (LARGE, NEW)):
            if islands in sets and reference in sets:
                gained, lost, p_closed, p_cost = compare(sets[islands], sets[reference])
                tests.append([name, f"{islands} against {reference}", gained, lost, p_value(p_closed), p_value(p_cost)])
    header = ["Mission", "islands", "closed", "cost", "worst", "evaluations", "until closed", "time [s]"]
    print(markdown([*header, "propellant if closed", "best member from"], table))
    print()
    print(
        markdown(["Mission", "sets", "only the first closes", "only the second", "p", "p of the cost above 1"], tests)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["run", "report"])
    parser.add_argument("length", choices=LENGTHS, nargs="?", default="short")
    parser.add_argument("--missions", nargs="+", choices=SHORT + LONG)
    chosen = parser.parse_args()
    if chosen.command == "run":
        run(chosen.length, chosen.missions)
    else:
        report()
