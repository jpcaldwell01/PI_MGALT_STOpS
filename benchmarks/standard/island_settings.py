"""Whether settings of GA and MBH that helped on the functions of COCO also help on missions.

    python benchmarks/standard/island_settings.py run       # hours. Stop it at any time, it goes on where it was
    python benchmarks/standard/island_settings.py report

GA mates by random crossover now, and the other way is 'blending'. MBH changes every variable by up to a share of its
value, and halves that share after each success. The other ways take the share of the range of the variable, or keep
it. The shares are those of the mission. Departure dates move by a share of their window in any case.

Each island runs alone, and all four together. Every setting gets as many evaluations as the present one, or as much
time, on average: the generations, members and tries of all its islands are scaled, with a scale from trial runs with
other seeds. Runs at equal evaluations go side by side. Runs at equal time go one after the other.

Decided before the first run: seeds, missions and settings. A setting is compared with the present one over the same
seeds by a signed-rank test on the logarithm of the cost. The p-values of a budget are corrected together (Holm).

The steps of MBH are replaced in the processes of this benchmark. The package does not have these settings.

The results of 2026-12-31 are in ``README.md``.
"""

import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.stats import wilcoxon
from tables import markdown, spread

from mgalt_stops.islands import mbh
from mgalt_stops.islands.random import random_float
from mgalt_stops.islands.repair import repair_dates
from mgalt_stops.missions import get_mission
from mgalt_stops.optimizer import optimize
from mgalt_stops.options import IslandOptions

RESULTS = Path(__file__).parents[2] / "results" / "island_settings"
WORKERS = 4  # processes, or threads of a run that is timed
SEEDS = range(7001, 7031)
TRIAL_SEEDS = range(6901, 6905)
BUDGETS = ("evaluations", "seconds")
MISSIONS = (
    "custom",
    "demo_short",
    "MGALT_STOpS_T2_DIR_SHORT",
    "EVMVEJ_IN",
    "LT_STOpS_IN_SHORT",
    "LT_STOpS_DIR_SHORT",
)
FOUR = ("DE", "GA", "PSO", "MBH")
PRESENT, BLENDING = "present", "blending"
STEPS = {  # steps in proportion to the range, and halved after a success
    "steps by value, not halved": (False, False),
    "steps by range": (True, True),
    "steps by range, not halved": (True, False),
}
BOTH = "blending, and steps by range, not halved"
SETTINGS = {
    ("GA",): (PRESENT, BLENDING),
    ("MBH",): (PRESENT, *STEPS),
    FOUR: (PRESENT, BLENDING, *STEPS, BOTH),
}


def perturb_by_range(problem, rng, member, percent):
    """As ``mbh.perturb``, but with a share of the range of every variable instead of its value."""
    space = problem.space
    change = (space.high - space.low) * percent
    changed = random_float(rng, member - change, member + change, len(member))
    switches = np.flatnonzero(space.switches)
    flipped = switches[rng.random(len(switches)) < percent]
    changed[switches] = member[switches]
    changed[flipped] = 1 - member[flipped]
    return repair_dates(problem, np.clip(changed, space.low, space.high))


def explore_without_halving(problem, rng, cost, member, leg_costs, tries, tolerance, spread):
    """As ``mbh.explore_basin``, but the steps keep their size. The tolerance is still halved."""
    failures = evaluations = 0
    while failures < tries:
        evaluations += 1
        result = mbh.evaluate(problem, mbh.perturb(problem, rng, member, spread))
        if result.cost < cost and mbh._is_feasible(problem, result, tolerance):
            cost, member, leg_costs = result.cost, result.member, result.leg_costs
            failures = 0
            tolerance /= 2
        else:
            failures += 1
    return cost, member, leg_costs, evaluations


def build(name, islands, setting, scale, threads):
    mission = get_mission(name)
    if name == "EVMVEJ_IN":  # its own settings take minutes
        short = get_mission("demo_short")
        mission = replace(mission, islands=short.islands, ga=short.ga, de=short.de, pso=short.pso, mbh=short.mbh)

    def scaled(count):
        return max(1, round(count * scale))

    options = mission.mbh
    return replace(
        mission,
        parallel=threads > 1,
        workers=threads,
        islands=IslandOptions(mission.islands.migrations, list(islands)),
        ga=replace(
            mission.ga,
            generations=scaled(mission.ga.generations),
            mating_method="blending" if setting in (BLENDING, BOTH) else mission.ga.mating_method,
        ),
        de=replace(mission.de, generations=scaled(mission.de.generations)),
        pso=replace(mission.pso, steps=scaled(mission.pso.steps)),
        mbh=replace(
            options,
            global_members=scaled(options.global_members),
            global_tries=scaled(options.global_tries),
            local_members=scaled(options.local_members),
            local_tries=scaled(options.local_tries),
        ),
    )


def run_once(case):
    name, islands, setting, scale, seed, threads = case
    by_range, halved = STEPS.get("steps by range, not halved" if setting == BOTH else setting, (False, True))
    explore = mbh.explore_basin if halved else explore_without_halving
    basins = []

    def watched(problem, rng, cost, *rest):
        found = explore(problem, rng, cost, *rest)
        basins.append((found[0] < cost, found[3]))
        return found

    with (
        patch.object(mbh, "perturb", perturb_by_range if by_range else mbh.perturb),
        patch.object(mbh, "explore_basin", watched),
    ):
        result = optimize(build(name, islands, setting, scale, threads), seed, lambda progress: None)
    return {
        "cost": float(result.best.cost),
        "evaluations": result.evaluations,
        "seconds": result.seconds,
        "basins": len(basins),
        "better_basins": int(sum(better for better, _ in basins)),
        "basin_evaluations": int(sum(count for _, count in basins)),
    }


def read(name):
    path = RESULTS / f"{name}.jsonl"
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()] if path.exists() else []


def append(name, row):
    RESULTS.mkdir(parents=True, exist_ok=True)
    with (RESULTS / f"{name}.jsonl").open("a", encoding="utf-8") as file:
        file.write(json.dumps(row) + "\n")


def run(budgets, missions):
    os.environ["OPENBLAS_NUM_THREADS"] = "1"  # see processes.py
    scales = {(r["budget"], r["mission"], r["islands"], r["setting"]): r["scale"] for r in read("scales")}
    done = {(r["budget"], r["mission"], r["islands"], r["setting"], r["seed"]) for r in read("runs")}
    with ProcessPoolExecutor(WORKERS) as pool:
        for budget in budgets:

            def run_all(cases, budget=budget):
                if budget == "evaluations":
                    return pool.map(run_once, [(*case, 1) for case in cases])
                return (run_once((*case, WORKERS)) for case in cases)

            for name in missions:
                for islands, settings in SETTINGS.items():
                    target = None
                    for setting in settings:
                        key = (budget, name, "+".join(islands), setting)
                        left = [seed for seed in SEEDS if (*key, seed) not in done]
                        if not left:
                            continue
                        if key not in scales:
                            if budget == "seconds":  # compile or load everything before the clock starts
                                run_once((name, islands, setting, 0.1, 0, WORKERS))
                            if target is None:
                                target = _used(run_all, budget, (name, islands, PRESENT, 1.0))
                            scales[key] = 1.0 if setting == PRESENT else _scale(run_all, budget, key, islands, target)
                            append("scales", _named(key) | {"scale": scales[key], "target": target})
                        started = time.perf_counter()
                        rows = run_all([(name, islands, setting, scales[key], seed) for seed in left])
                        for seed, row in zip(left, rows, strict=True):
                            append("runs", _named(key) | {"seed": seed, "scale": scales[key]} | row)
                        print(*key, f"scale {scales[key]:.2f}, {time.perf_counter() - started:.0f} s", flush=True)


def _named(key):
    return dict(zip(("budget", "mission", "islands", "setting"), key, strict=True))


def _used(run_all, budget, case):
    return float(np.mean([row[budget] for row in run_all([(*case, seed) for seed in TRIAL_SEEDS])]))


def _scale(run_all, budget, key, islands, target):
    """The scale at which the setting uses ``target`` on average. The use is not quite proportional to it."""
    scale = 1.0
    for _ in range(6):
        used = _used(run_all, budget, (key[1], islands, key[3], scale))
        if abs(target / used - 1) < 0.03:
            break
        scale *= target / used
    return scale


def holm(p_values):
    """Corrected for the number of tests."""
    order = np.argsort(p_values)
    corrected = np.maximum.accumulate(np.array(p_values)[order] * np.arange(len(order), 0, -1))
    result = np.empty(len(order))
    result[order] = np.minimum(1, corrected)
    return result


def compare(rows):
    """One line for each mission, set of islands and setting, with the ratio of the costs to the present setting."""
    by_key = {}
    for row in rows:
        by_key.setdefault((row["mission"], row["islands"], row["setting"]), {})[row["seed"]] = row
    lines = []
    for (name, islands, setting), runs in by_key.items():
        present = by_key[name, islands, PRESENT]
        seeds = sorted(runs.keys() & present.keys())
        logs = np.log10(np.maximum([[of[seed]["cost"] for of in (runs, present)] for seed in seeds], 1e-9))
        difference = logs[:, 0] - logs[:, 1]
        line = {"mission": name, "islands": islands, "setting": setting, "seeds": len(seeds), "runs": runs.values()}
        if setting != PRESENT:
            line["ratio"] = 10 ** np.median(difference)
            line["better"], line["worse"] = int(np.sum(difference < 0)), int(np.sum(difference > 0))
            line["p"] = float(wilcoxon(difference).pvalue) if np.any(difference) else 1.0
        lines.append(line)
    tested = [line for line in lines if "p" in line]
    for line, corrected in zip(tested, holm([line["p"] for line in tested]), strict=True):
        line["corrected"] = float(corrected)
    return lines


def p_value(p):
    return "<0.001" if p < 0.001 else f"{p:.3f}"


def over_all_missions(rows):
    """Blending against the present mating, with one value per seed: the mean over the missions of the change in log
    cost, each in units of its spread. Added after the results were seen."""
    costs = {(row["islands"], row["setting"], row["mission"], row["seed"]): row["cost"] for row in rows}
    lines = []
    for islands in ("GA", "+".join(FOUR)):
        change = np.log10(
            [
                [costs[islands, BLENDING, name, seed] / costs[islands, PRESENT, name, seed] for seed in SEEDS]
                for name in MISSIONS
            ]
        )
        p = wilcoxon((change / change.std(axis=1, keepdims=True)).mean(axis=0)).pvalue
        lines.append([islands, f"{np.sum(change < 0)} / {np.sum(change > 0)}", p_value(p)])
    return markdown(["Blending, over all missions", "better / worse", "p"], lines)


def report():
    for budget in BUDGETS:
        rows = [row for row in read("runs") if row["budget"] == budget]
        if not rows:
            continue
        table = []
        for line in compare(rows):
            runs = list(line["runs"])

            def mean(key, runs=runs):
                return np.mean([row[key] for row in runs])

            cells = [line["mission"], line["islands"], line["setting"], line["seeds"], f"{mean('evaluations'):,.0f}"]
            cells += [f"{mean('seconds'):.1f}", f"{mean('basins'):.1f}", spread([row["cost"] for row in runs])]
            if "p" in line:
                cells += [f"{line['ratio']:.2f}", f"{line['better']} / {line['worse']}"]
                cells += [p_value(line["p"]), p_value(line["corrected"])]
            table.append(cells + [""] * (12 - len(cells)))
        header = ["Mission", "islands", "setting", "seeds", "evaluations", "time [s]", "basins", "cost"]
        print(f"\nEqual {budget}:\n")
        print(markdown([*header, "ratio", "better / worse", "p", "p corrected"], table))
        if len(rows) == len(SEEDS) * len(MISSIONS) * sum(map(len, SETTINGS.values())):
            print(f"\n{over_all_missions(rows)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["run", "report"])
    parser.add_argument("--budget", nargs="+", choices=BUDGETS, default=BUDGETS)
    parser.add_argument("--missions", nargs="+", choices=MISSIONS, default=MISSIONS)
    chosen = parser.parse_args()
    if chosen.command == "run":
        run(chosen.budget, chosen.missions)
    else:
        report()
