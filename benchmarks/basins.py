"""How often basin hopping starts, and what it gains, for several feasibility tolerances.

    python benchmarks/basins.py run results.jsonl                       # everything: hours
    python benchmarks/basins.py run results.jsonl --missions indirect_2 --seeds 2000 2010 --budget evaluations
    python benchmarks/basins.py report results.jsonl

Monotonic basin hopping only searches around members whose arcs meet within a tolerance. Every run is a
whole optimization with the islands DE, GA, PSO and MBH, because MBH also starts from what the others found.

With looser tolerances MBH spends more evaluations. So the generations, members and tries of all islands are
scaled until a setting uses as many evaluations, or as much time, as the present one on average. The scale
comes from trial runs with other seeds than those of the results.
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import numpy as np
from evaluation import missions
from islands import mean, read
from scipy.stats import wilcoxon

from mgalt_stops.islands import mbh
from mgalt_stops.optimizer import optimize
from mgalt_stops.options import IslandOptions
from mgalt_stops.solvers.setup import FORWARD_ONLY

PRESENT = "present"
# Factors on the tolerance. With forward shooting it is a share of the sphere of influence, and already wide
FACTORS = {PRESENT: 1, "looser": 10, "loose": 100, "loosest": 1000}
FORWARD_FACTORS = {PRESENT: 1, "looser": 2, "loose": 5, "loosest": 10}
CONSTANT = "constant"  # 'loose' at the start, and no stricter after each migration
BEST = "best members"  # so wide that half of the 10 best members are feasible
SETTINGS = (*FACTORS, CONSTANT, BEST)

MISSIONS = (
    *(f"{solver}_{legs}" for solver in ("indirect", "direct") for legs in (1, 2, 5)),
    "lt_indirect",
    "lt_direct",
)
BUDGETS = ("evaluations", "seconds")
TRIAL_SEEDS = (500, 501, 502, 503)
FIRST_SEED, LAST_SEED = 2000, 2020  # the last one is not included


def build(name, setting, scale, parallel):
    """A mission with a setting of the tolerance. ``scale`` multiplies generations, members and tries of all islands."""
    mission = missions()[name]
    if name.endswith("_5"):  # its own settings take minutes
        short = missions()["indirect_2"]
        mission = replace(mission, islands=short.islands, ga=short.ga, de=short.de, pso=short.pso, mbh=short.mbh)

    def scaled(count):
        return max(1, round(count * scale))

    options = mission.mbh
    factors = FORWARD_FACTORS if mission.solver in FORWARD_ONLY else FACTORS
    percent = np.array(options.feasibility_percent) * factors.get(setting, factors["loose"])
    if setting == CONSTANT:
        percent[:] = percent[0]
    return replace(
        mission,
        parallel=parallel,
        islands=IslandOptions(mission.islands.migrations),
        ga=replace(mission.ga, generations=scaled(mission.ga.generations)),
        de=replace(mission.de, generations=scaled(mission.de.generations)),
        pso=replace(mission.pso, steps=scaled(mission.pso.steps)),
        mbh=replace(
            options,
            feasibility_percent=tuple(percent),
            global_members=scaled(options.global_members),
            global_tries=scaled(options.global_tries),
            local_members=scaled(options.local_members),
            local_tries=scaled(options.local_tries),
        ),
    )


def tolerance_of_the_best(problem, results):
    """The tolerance with which half of the 10 best members are feasible."""
    best = sorted(results, key=lambda result: result.cost)[:10]
    low, high = -9.0, 4.0  # powers of 10
    for _ in range(20):
        middle = (low + high) / 2
        if 2 * sum(mbh._is_feasible(problem, result, 10**middle) for result in best) >= len(best):
            high = middle
        else:
            low = middle
    return 10**high


def run_once(arguments):
    """The result of an optimization, and what each search of MBH did."""
    name, setting, scale, seed, parallel = arguments
    searches, find_tolerance, explore = [], mbh.search_tolerance, mbh.explore_basin

    def watched_tolerance(run, results):
        tolerance = tolerance_of_the_best(run.problem, results) if setting == BEST else find_tolerance(run, results)
        searches.append({"tolerance": tolerance, "best": min(result.cost for result in results), "basins": []})
        return tolerance

    def watched_explore(problem, rng, cost, *rest):
        found = explore(problem, rng, cost, *rest)
        searches[-1]["basins"].append((float(cost), float(found[0]), found[3]))
        return found

    with (
        patch.object(mbh, "search_tolerance", watched_tolerance),
        patch.object(mbh, "explore_basin", watched_explore),
    ):
        result = optimize(build(name, setting, scale, parallel), seed, lambda progress: None)

    used = [search for search in searches if search["basins"]]
    rounds, after_basins = 0, False  # a global search with basins is followed by a local one
    for search in searches:
        is_global, after_basins = not after_basins, not after_basins and bool(search["basins"])
        rounds += is_global and after_basins
    basins = np.array([basin for search in used for basin in search["basins"]]).reshape(-1, 3)
    # What the basins did for the best member of their search, as a power of 10
    gains = [np.log10(min(search["best"], min(b[1] for b in search["basins"])) / search["best"]) for search in used]
    return {
        "cost": result.best.cost,
        "evaluations": result.evaluations,
        "seconds": result.seconds,
        "rounds": len(result.islands),
        "rounds_with_basins": rounds,
        "basins": len(basins),
        "better": int(np.sum(basins[:, 1] < basins[:, 0])),
        "basin_evaluations": int(basins[:, 2].sum()),
        "gain": float(np.median(gains)) if gains else 0.0,
    }


def find_scale(run_all, name, setting, budget, target):
    """The scale at which a setting uses ``target`` evaluations or seconds on average."""
    scale = 0.1  # loose settings would take very long at full size
    for _ in range(8):  # the use is not quite proportional to the scale
        used = mean(run_all([(name, setting, scale, seed) for seed in TRIAL_SEEDS]), budget)
        if abs(target / used - 1) < 0.03:
            break
        scale *= target / used
    return scale


def run(file, names, settings, budgets, seeds, jobs):
    """Run what is not in the file yet, and add it."""
    done = {(row["mission"], row["setting"], row["budget"], row["seed"]) for row in read(file)}
    with ProcessPoolExecutor(jobs) as pool:

        def side_by_side(work):
            return list(pool.map(run_once, [(*arguments, False) for arguments in work]))

        def one_at_a_time(work):
            return [run_once((*arguments, True)) for arguments in work]

        for budget in budgets:
            run_all = side_by_side if budget == "evaluations" else one_at_a_time
            for name in names:
                run_once((name, PRESENT, 0.1, 0, True))  # compile or load everything before the clock starts
                target = mean(run_all([(name, PRESENT, 1.0, seed) for seed in TRIAL_SEEDS]), budget)
                for setting in settings:
                    left = [seed for seed in seeds if (name, setting, budget, seed) not in done]
                    if not left:
                        continue
                    scale = 1.0 if setting == PRESENT else find_scale(run_all, name, setting, budget, target)
                    rows = run_all([(name, setting, scale, seed) for seed in left])
                    with file.open("a") as lines:
                        for seed, row in zip(left, rows, strict=True):
                            key = {"mission": name, "setting": setting, "budget": budget, "seed": seed, "scale": scale}
                            lines.write(json.dumps(key | row) + "\n")
                    print(f"{budget:11} {name:12} {setting:13} scale {scale:5.2f}", flush=True)


def report(file):
    """Print a table for every mission and budget."""
    rows = read(file)
    for budget in BUDGETS:
        for name in dict.fromkeys(row["mission"] for row in rows if row["budget"] == budget):
            chosen = [row for row in rows if row["budget"] == budget and row["mission"] == name]
            present = {row["seed"]: row["cost"] for row in chosen if row["setting"] == PRESENT}
            print(f"\n{name}, equal {budget}")
            print(f"{'setting':13}{'runs':>5}{'scale':>6}{'evaluations':>12}{'seconds':>8}{'started':>8}", end="")
            print(f"{'basins':>7}{'better':>7}{'share':>6}{'gain':>6}{'median':>10}{'quartiles':>21}", end="")
            print(f"{'ratio':>7}{'wins':>7}{'p':>7}")
            for setting in dict.fromkeys(row["setting"] for row in chosen):
                print(_line(setting, [row for row in chosen if row["setting"] == setting], present))


def _line(setting, runs, present):
    """started: share of the rounds of MBH with basins. basins: per run. better: share of them that found a
    better member. share: of all evaluations. gain: factor on the best cost of a search with basins."""

    def total(key):
        return sum(row[key] for row in runs)

    low, median, high = np.percentile([row["cost"] for row in runs], (25, 50, 75))
    basins = total("basins")
    gains = [row["gain"] for row in runs if row["basins"]]
    line = (
        f"{setting:13}{len(runs):5}{runs[0]['scale']:6.2f}{mean(runs, 'evaluations'):12.0f}{mean(runs, 'seconds'):8.2f}"
        f"{total('rounds_with_basins') / total('rounds'):8.0%}{basins / len(runs):7.1f}"
        f"{total('better') / max(1, basins):7.0%}{total('basin_evaluations') / total('evaluations'):6.0%}"
        f"{10 ** np.median(gains) if gains else 1:6.2f}{median:10.4g}{f'{low:.3g} to {high:.3g}':>21}"
    )
    pairs = [(row["cost"], present[row["seed"]]) for row in runs if row["seed"] in present]
    if setting == PRESENT or len(pairs) < 2:
        return line
    difference = np.diff(np.log10(np.maximum(pairs, 1e-9)))[:, 0] * -1
    p = wilcoxon(difference).pvalue if np.any(difference) else 1.0
    return line + f"{10 ** np.median(difference):7.2f}{f'{np.sum(difference < 0)}/{len(pairs)}':>7}{p:7.3f}"


def main():
    """Read the command line."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    runs = commands.add_parser("run", help="run the comparison and add the results to a file")
    runs.add_argument("file", type=Path)
    runs.add_argument("--missions", nargs="+", default=MISSIONS, choices=MISSIONS, metavar="mission")
    runs.add_argument("--settings", nargs="+", default=SETTINGS, choices=SETTINGS, metavar="setting")
    runs.add_argument("--budget", nargs="+", default=BUDGETS, choices=BUDGETS)
    runs.add_argument("--seeds", nargs=2, type=int, default=(FIRST_SEED, LAST_SEED), metavar=("first", "end"))
    runs.add_argument("--jobs", type=int, default=4, help="runs side by side at equal evaluations")
    commands.add_parser("report", help="compare the results in a file").add_argument("file", type=Path)
    arguments = parser.parse_args()
    if arguments.command == "report":
        report(arguments.file)
    else:
        run(
            arguments.file,
            arguments.missions,
            arguments.settings,
            arguments.budget,
            range(*arguments.seeds),
            arguments.jobs,
        )


if __name__ == "__main__":
    main()
