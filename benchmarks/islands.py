"""Compare sets of islands on several missions, at equal numbers of evaluations and at equal wall time.

    python benchmarks/islands.py run results.jsonl                     # everything: hours
    python benchmarks/islands.py run results.jsonl --missions demo_short --seeds 1000 1010 --budget evaluations
    python benchmarks/islands.py report results.jsonl

The present four islands with their usual settings are the reference. Every other set runs just as many
rounds, with the generations of all its islands scaled so that it uses the same number of evaluations, or
the same time, as the reference on average. The scale comes from trial runs with other seeds than those of
the results. Runs that measure time go one at a time, on all cores as a user would run them. Those at equal
evaluations go side by side, because their results do not depend on the time.

Results are added to the file, and finished runs are not repeated. The report compares each set with the
reference over the same seeds: medians, quartiles, the ratio of the costs, and a paired signed-rank test.
Only the solver's costs are compared, never a model's predictions.
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.stats import wilcoxon

from mgalt_stops.missions import get_mission
from mgalt_stops.optimizer import optimize
from mgalt_stops.options import IslandOptions, LMOptions, SurrogateOptions

REFERENCE = "four"
SETS = {
    REFERENCE: ("DE", "GA", "PSO", "MBH"),
    "four+lm": ("DE", "GA", "PSO", "MBH", "LM"),
    "lm for MBH": ("DE", "GA", "PSO", "LM"),
    "lm": ("LM",),
    "four+surrogate": ("DE", "GA", "PSO", "MBH", "SURROGATE"),
    "for GA": ("DE", "SURROGATE", "PSO", "MBH"),
    "for PSO": ("DE", "GA", "SURROGATE", "MBH"),
    "surrogate": ("SURROGATE",),
    # The same proposals without a model, and with a linear model instead of the network
    "no model": ("SURROGATE",),
    "linear": ("SURROGATE",),
    "four+no model": ("DE", "GA", "PSO", "MBH", "SURROGATE"),
}
VARIANTS = {"no model": {"model": False}, "four+no model": {"model": False}, "linear": {"hidden": ()}}
MISSIONS = (
    "demo_short",
    "MGALT_STOpS_T2_DIR_SHORT",
    "EVMVEJ_IN",
    "EVMVEJ_IN_6t",
    "LT_STOpS_IN_SHORT",
    "LT_STOpS_DIR_SHORT",
    "custom",
)
LIGHTER = "EVMVEJ_IN_6t"  # with 6,000 kg instead of 20,000, so that the engine can close all five legs
BUDGETS = ("evaluations", "seconds")
POPULATION, GENERATIONS = 75, 30  # of the surrogate island before scaling, as DE has in the short missions
SEARCHES, STEPS = 20, 40  # of the LM island
TRIAL_SEEDS = (500, 501, 502, 503)
FIRST_SEED, LAST_SEED = 1000, 1012  # the last one is not included


def build(name, islands, scale, parallel):
    """A mission with a set of islands, and all generations times ``scale``."""
    mission = get_mission(name.removesuffix("_6t"))
    if name == LIGHTER:
        mission = replace(mission, thrust=replace(mission.thrust, mass=6000))
    if name.startswith("EVMVEJ"):  # its own settings take minutes
        short = get_mission("demo_short")
        mission = replace(
            mission, islands=short.islands, ga=short.ga, de=short.de, pso=short.pso, mbh=short.mbh, surrogate=None
        )

    def scaled(count):
        return max(1, round(count * scale))

    return replace(
        mission,
        parallel=parallel,
        islands=IslandOptions(mission.islands.migrations, list(SETS[islands])),
        ga=replace(mission.ga, generations=scaled(mission.ga.generations)),
        de=replace(mission.de, generations=scaled(mission.de.generations)),
        pso=replace(mission.pso, steps=scaled(mission.pso.steps)),
        mbh=replace(mission.mbh, global_members=scaled(mission.mbh.global_members)),
        lm=LMOptions(SEARCHES, scaled(STEPS)),
        surrogate=SurrogateOptions(POPULATION, scaled(GENERATIONS), **VARIANTS.get(islands, {})),
    )


def run_once(arguments):
    name, islands, scale, seed, parallel = arguments
    result = optimize(build(name, islands, scale, parallel), seed, lambda progress: None)
    return {"cost": result.best.cost, "evaluations": result.evaluations, "seconds": result.seconds}


def mean(rows, key):
    return float(np.mean([row[key] for row in rows]))


def find_scale(run_all, name, islands, budget, target):
    """The scale at which a set uses ``target`` evaluations or seconds on average."""
    scale = 1.0
    for _ in range(3):  # the use is not quite proportional to the scale
        used = mean(run_all([(name, islands, scale, seed) for seed in TRIAL_SEEDS]), budget)
        scale *= target / used
        if abs(target / used - 1) < 0.02:
            break
    return scale


def run(file, missions, sets, budgets, seeds, jobs):
    done = {(row["mission"], row["set"], row["budget"], row["seed"]) for row in read(file)}
    with ProcessPoolExecutor(jobs) as pool:

        def side_by_side(work):
            return list(pool.map(run_once, [(*arguments, False) for arguments in work]))

        def one_at_a_time(work):
            return [run_once((*arguments, True)) for arguments in work]

        for budget in budgets:
            run_all = side_by_side if budget == "evaluations" else one_at_a_time
            for name in missions:
                if budget == "seconds":  # compile or load everything before the clock starts
                    for islands in sets:
                        run_once((name, islands, 0.1, 0, True))
                target = None
                for islands in sets:
                    left = [seed for seed in seeds if (name, islands, budget, seed) not in done]
                    if not left:
                        continue
                    scale = 1.0
                    if islands != REFERENCE:
                        if target is None:
                            target = mean(run_all([(name, REFERENCE, 1.0, seed) for seed in TRIAL_SEEDS]), budget)
                        scale = find_scale(run_all, name, islands, budget, target)
                    rows = run_all([(name, islands, scale, seed) for seed in left])
                    with file.open("a") as lines:
                        for seed, row in zip(left, rows, strict=True):
                            key = {"mission": name, "set": islands, "budget": budget, "seed": seed, "scale": scale}
                            lines.write(json.dumps(key | row) + "\n")
                    print(
                        f"{budget:11} {name:26} {islands:15} scale {scale:5.2f}  "
                        f"median cost {np.median([row['cost'] for row in rows]):.4g}",
                        flush=True,
                    )


def read(file):
    return [json.loads(line) for line in file.read_text().splitlines()] if file.exists() else []


def report(file):
    rows = read(file)
    for budget in BUDGETS:
        for name in dict.fromkeys(row["mission"] for row in rows if row["budget"] == budget):
            chosen = [row for row in rows if row["budget"] == budget and row["mission"] == name]
            by_set = {
                islands: {row["seed"]: row for row in chosen if row["set"] == islands}
                for islands in dict.fromkeys(row["set"] for row in chosen)
            }
            print(f"\n{name}, equal {budget}")
            print(f"{'set':15}{'runs':>5}{'evaluations':>12}{'seconds':>9}{'median':>11}{'quartiles':>23}", end="")
            print(f"{'ratio':>8}{'better':>8}{'p':>8}")
            for islands, runs in by_set.items():
                print(_line(islands, runs, by_set.get(REFERENCE, {})))


def _line(islands, runs, reference):
    costs = np.array([row["cost"] for row in runs.values()])
    low, median, high = np.percentile(costs, (25, 50, 75))
    line = (
        f"{islands:15}{len(costs):5}{mean(runs.values(), 'evaluations'):12.0f}{mean(runs.values(), 'seconds'):9.2f}"
        f"{median:11.4g}{f'{low:.3g} to {high:.3g}':>23}"
    )
    seeds = sorted(runs.keys() & reference.keys())
    if islands == REFERENCE or len(seeds) < 2:
        return line
    logs = np.array([[np.log10(max(of[seed]["cost"], 1e-9)) for of in (runs, reference)] for seed in seeds])
    difference = logs[:, 0] - logs[:, 1]
    p = wilcoxon(difference).pvalue if np.any(difference) else 1.0
    return line + f"{10 ** np.median(difference):8.2g}{f'{np.sum(difference < 0)}/{len(seeds)}':>8}{p:8.3f}"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    runs = commands.add_parser("run", help="run the comparison and add the results to a file")
    runs.add_argument("file", type=Path)
    runs.add_argument("--missions", nargs="+", default=MISSIONS, choices=MISSIONS, metavar="mission")
    runs.add_argument("--sets", nargs="+", default=list(SETS), choices=SETS, metavar="set")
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
            arguments.sets,
            arguments.budget,
            range(*arguments.seeds),
            arguments.jobs,
        )


if __name__ == "__main__":
    main()
