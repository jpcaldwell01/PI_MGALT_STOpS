"""Compare sets of islands on several missions, at equal numbers of evaluations and at equal wall time.

    python benchmarks/islands.py run results.jsonl                     # everything: many hours
    python benchmarks/islands.py run results.jsonl --missions demo_short --seeds 1000 1010 --budget evaluations
    python benchmarks/islands.py report results.jsonl --reference lm

The four original islands with their usual settings define the budget, times ``--effort``. Every set of islands runs
just as many rounds, with the generations of all its islands scaled so that it uses the same number of evaluations, or
the same time, on average. The scale comes from trial runs with other seeds than those of the results. Runs that
measure time go one at a time, on all cores as a user would run them, and the time that models take to learn counts.
Those at equal evaluations go side by side, because their results do not depend on the time.

Results are added to the file, and finished runs are not repeated. The report compares each set with a reference over
the same seeds, by four numbers of each run: the lowest cost, when the first trajectory closed, how many different
ones closed, and the least propellant. A paired signed-rank test shows whether a difference can be chance, with Holm's
correction for the number of comparisons. All numbers come from the solver, never from a model's predictions.
"""

import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")  # the runs side by side would disturb each other

import numpy as np
from scipy.stats import wilcoxon

from mgalt_stops.islands import lm
from mgalt_stops.missions import get_mission
from mgalt_stops.optimizer import optimize
from mgalt_stops.options import GenerativeOptions, IslandOptions, LMOptions, SurrogateOptions
from mgalt_stops.presets import MBH
from mgalt_stops.problem import evaluate_all

REFERENCE = "four"
SETS = {
    REFERENCE: ("DE", "GA", "PSO", "MBH"),
    "four+lm": ("DE", "GA", "PSO", "MBH", "LM"),
    "four+surrogate": ("DE", "GA", "PSO", "MBH", "SURROGATE"),
    "four+generative": ("DE", "GA", "PSO", "MBH", "GENERATIVE"),
    "lm for MBH": ("DE", "GA", "PSO", "LM"),
    "lm for MBH+gen.": ("DE", "GA", "PSO", "LM", "GENERATIVE"),
    "lm": ("LM",),
    "surrogate": ("SURROGATE",),
    "linear": ("SURROGATE",),  # a linear model instead of the network
    "no model": ("SURROGATE",),  # all starts at random
    "generative": ("GENERATIVE",),
    "trained only": ("GENERATIVE",),
    "learned only": ("GENERATIVE",),  # from this run, without the network that comes with the package
}
VARIANTS = {
    "linear": {"hidden": ()},
    "no model": {"unguided": 1.0},
    "trained only": {"learned": 0.0},
    "learned only": {"trained": False},
}
LIGHTER = "EVMVEJ_IN_6t"  # with 6,000 kg instead of 20,000, so that the engine can close all five legs
PROPELLANT = "_propellant"  # the same mission with that goal
MISSIONS = (
    "demo_short",
    "MGALT_STOpS_T2_DIR_SHORT",
    "EVMVEJ_IN",
    LIGHTER,
    "LT_STOpS_IN_SHORT",
    "LT_STOpS_DIR_SHORT",
    "custom",
    "MGALT_STOpS_T2_DIR_SHORT" + PROPELLANT,
    "LT_STOpS_DIR_SHORT" + PROPELLANT,
)
BUDGETS = ("evaluations", "seconds")
# The sets do not depend on the islands that a mission has by default
MIGRATIONS = 2
MBH_SETTINGS = {"MGALT_STOpS_T2_DIR_SHORT": "750_300"}  # all others have 1450_75
SEARCHES, STEPS = 20, 40  # of the LM, surrogate and generative islands, before scaling
NEVER = float("inf")
TRIAL_SEEDS = (500, 501, 502, 503)
FIRST_SEED, LAST_SEED = 1000, 1012  # the last one is not included


def build(name, islands, scale, parallel):
    """A mission with a set of islands, and all generations times ``scale``."""
    goal = "propellant" if name.endswith(PROPELLANT) else "cost"
    mission_name = name.removesuffix(PROPELLANT).removesuffix("_6t")
    mission = replace(get_mission(mission_name), goal=goal)
    if name == LIGHTER:
        mission = replace(mission, thrust=replace(mission.thrust, mass=6000))
    if name.startswith("EVMVEJ"):  # its own settings take minutes
        short = get_mission("demo_short")
        mission = replace(mission, islands=short.islands, ga=short.ga, de=short.de, pso=short.pso)

    mbh = MBH[MBH_SETTINGS.get(mission_name, "1450_75")]

    def scaled(count):
        return max(1, round(count * scale))

    return replace(
        mission,
        parallel=parallel,
        islands=IslandOptions(MIGRATIONS, list(SETS[islands])),
        ga=replace(mission.ga, generations=scaled(mission.ga.generations)),
        de=replace(mission.de, generations=scaled(mission.de.generations)),
        pso=replace(mission.pso, steps=scaled(mission.pso.steps)),
        mbh=replace(mbh, global_members=scaled(mbh.global_members)),
        lm=LMOptions(SEARCHES, scaled(STEPS)),
        surrogate=SurrogateOptions(SEARCHES, scaled(STEPS), **_variant(islands, "SURROGATE")),
        generative=GenerativeOptions(SEARCHES, scaled(STEPS), **_variant(islands, "GENERATIVE")),
    )


def _variant(islands, algorithm):
    """Options that make a set different from others with the same islands."""
    return VARIANTS.get(islands, {}) if algorithm in SETS[islands] else {}


class FirstClosing:
    """Notes after how many evaluations and seconds of a run a trajectory closes, from its progress reports."""

    def __init__(self):
        self.start, self.used = time.perf_counter(), {}
        self.evaluations = self.seconds = NEVER

    def __call__(self, progress):
        self.used[progress.migration, progress.island] = progress.evaluations
        if self.evaluations == NEVER and progress.best_cost < 1:
            self.evaluations, self.seconds = sum(self.used.values()), time.perf_counter() - self.start


def families(problem, members):
    """How many of these members are really different: by a tenth of the range of a date, or by 60 deg in the thrust."""
    layout, (low, high) = problem.space.layout, problem.space.limits
    dates = [0] + [layout.time_of_flight(leg) for leg in range(layout.legs)]
    dates = [gene for gene in dates if high[gene] > low[gene]]
    places = (members[:, dates] - low[dates]) / (high - low)[dates] / 0.1
    directions = np.zeros((len(members), 1))
    if problem.mission.solver in lm.STEERED_BY_COSTATES:
        starts = [
            layout.steering_genes(leg).start + arc for leg in range(layout.legs) for arc in range(0, layout.steering, 3)
        ]
        directions = np.stack([np.arctan2(-members[:, i], -members[:, i + 1]) for i in starts], axis=1)
    found = []
    for i in range(len(members)):
        turned = np.abs((directions[i] - directions[found] + np.pi) % (2 * np.pi) - np.pi) / np.radians(60)
        if not found or np.maximum(np.abs(places[i] - places[found]).max(axis=1), turned.max(axis=1)).min() > 1:
            found.append(i)
    return len(found)


def run_once(arguments):
    """One optimization and the numbers that the report compares. ``arguments`` is one tuple, for the process pool."""
    name, islands, scale, seed, parallel = arguments
    lm.KEEP = 100_000  # closed trajectories of an island, to count them all
    first = FirstClosing()
    result = optimize(build(name, islands, scale, parallel), seed, first)
    problem = result.problem
    closed = [found.members[found.costs < 1] for migration in result.islands for found in migration]
    closed = np.unique(np.vstack(closed), axis=0)
    burned = [evaluation.propellant for evaluation in evaluate_all(problem, closed)] if len(closed) else []
    if result.best.cost < 1:
        burned.append(result.best.propellant)
    return {
        "cost": result.best.cost,
        "evaluations": result.evaluations,
        "seconds": result.seconds,
        "first_evaluations": first.evaluations,
        "first_seconds": first.seconds,
        "closed": len(closed),
        "families": families(problem, closed),
        "propellant": min(burned, default=1.0),  # share of the mass at launch. 1 if nothing has closed
    }


def mean(rows, key):
    """Average of a number over some runs."""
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


def run(file, missions, sets, budgets, seeds, jobs, effort):
    """Run what is not in the file yet, and add it."""
    done = {(row["mission"], row["set"], row["budget"], row["seed"]) for row in read(file) if row["effort"] == effort}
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
                    scale = effort
                    if islands != REFERENCE:
                        if target is None:
                            target = mean(run_all([(name, REFERENCE, effort, seed) for seed in TRIAL_SEEDS]), budget)
                        scale = find_scale(run_all, name, islands, budget, target)
                    rows = run_all([(name, islands, scale, seed) for seed in left])
                    with file.open("a") as lines:
                        for seed, row in zip(left, rows, strict=True):
                            key = {"mission": name, "set": islands, "budget": budget, "effort": effort, "seed": seed}
                            lines.write(json.dumps(key | {"scale": scale} | row) + "\n")
                    print(
                        f"{budget:11} {name:26} {islands:15} scale {scale:5.2f}  "
                        f"median cost {np.median([row['cost'] for row in rows]):.4g}",
                        flush=True,
                    )


def read(file):
    """All results in a file, or none if there is no file yet."""
    return [json.loads(line) for line in file.read_text().splitlines()] if file.exists() else []


# Name in the report, key, and +1 if more is better
MEASURES = (
    ("lowest cost", "cost", -1),
    ("first closing", None, -1),  # in evaluations or seconds, as the budget
    ("families", "families", 1),
    ("propellant", "propellant", -1),
)


def report(file, reference):
    """Print a table for every mission and budget, with each set against the ``reference``."""
    rows = read(file)
    groups = {}
    for row in rows:
        group = groups.setdefault((row["budget"], row["effort"], row["mission"]), {})
        group.setdefault(row["set"], {})[row["seed"]] = row
    chances = {}
    for group, sets in groups.items():
        for islands in sets.keys() - {reference} if reference in sets else ():
            for name, key, _ in MEASURES:
                chances[group, islands, name] = _chance(sets[islands], sets[reference], key or _first(group))
    chances = holm(chances)
    print(
        f"Medians. In brackets: seeds that are better and worse than {reference}, * if p < 0.05 after Holm's correction"
    )
    print(f"for all {len(chances)} comparisons. Propellant: share of the mass at launch.")
    for group, sets in sorted(groups.items()):
        budget, effort, mission = group
        print(f"\n{mission}, equal {budget}, effort {effort:g}")
        print(f"{'set':16}{'runs':>5}{'evaluations':>12}{'seconds':>8}{'closed':>8}", end="")
        print("".join(f"{name:>23}" for name, _, _ in MEASURES))
        for islands, runs in sets.items():
            line = f"{islands:16}{len(runs):5}{mean(runs.values(), 'evaluations'):12.0f}"
            line += f"{mean(runs.values(), 'seconds'):8.1f}{mean(runs.values(), 'closed'):8.1f}"
            for name, key, better in MEASURES:
                line += _cell(
                    runs, sets.get(reference, {}), key or _first(group), better, chances.get((group, islands, name))
                )
            print(line)


def _first(group):
    """Key of the first closing in the unit of the budget."""
    return f"first_{group[0]}"


def _pairs(runs, others, key):
    """The results of the seeds that both sets have (seeds, 2)."""
    seeds = sorted(runs.keys() & others.keys())
    return np.array([[runs[seed][key], others[seed][key]] for seed in seeds]).reshape(-1, 2)


def _chance(runs, others, key):
    """p of a paired signed-rank test. It uses the order of the differences, so it compares logarithms."""
    values = np.log10(np.clip(_pairs(runs, others, key), 1e-9, 1e12))
    difference = values[:, 0] - values[:, 1]
    return wilcoxon(difference).pvalue if np.any(difference) else 1.0


def holm(chances):
    """Correct the p values of many comparisons, so that one false alarm among all of them stays unlikely."""
    corrected, highest = {}, 0.0
    for rank, (key, p) in enumerate(sorted(chances.items(), key=lambda item: item[1])):
        highest = max(highest, min(1.0, p * (len(chances) - rank)))
        corrected[key] = highest
    return corrected


def _cell(runs, others, key, better, p):
    """Median, and how many seeds are better and worse than the reference."""
    cell = f"{np.median([row[key] for row in runs.values()]):.4g}"
    if p is not None:
        pairs = better * _pairs(runs, others, key)
        cell += f" ({np.sum(pairs[:, 0] > pairs[:, 1])}:{np.sum(pairs[:, 0] < pairs[:, 1])}){'*' if p < 0.05 else ' '}"
    return f"{cell:>23}"


def main():
    """Read the command line."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    runs = commands.add_parser("run", help="run the comparison and add the results to a file")
    runs.add_argument("file", type=Path)
    runs.add_argument("--missions", nargs="+", default=MISSIONS, choices=MISSIONS, metavar="mission")
    runs.add_argument("--sets", nargs="+", default=list(SETS), choices=SETS, metavar="set")
    runs.add_argument("--budget", nargs="+", default=BUDGETS, choices=BUDGETS)
    runs.add_argument("--seeds", nargs=2, type=int, default=(FIRST_SEED, LAST_SEED), metavar=("first", "end"))
    runs.add_argument("--jobs", type=int, default=4, help="runs side by side at equal evaluations")
    runs.add_argument("--effort", type=float, default=1.0, help="times the usual budget of the four islands")
    reports = commands.add_parser("report", help="compare the results in a file")
    reports.add_argument("file", type=Path)
    reports.add_argument("--reference", default=REFERENCE, choices=SETS, metavar="set")
    arguments = parser.parse_args()
    if arguments.command == "report":
        report(arguments.file, arguments.reference)
    else:
        run(
            arguments.file,
            arguments.missions,
            arguments.sets,
            arguments.budget,
            range(*arguments.seeds),
            arguments.jobs,
            arguments.effort,
        )


if __name__ == "__main__":
    main()
