"""The islands without missions: the 24 noiseless functions of COCO/BBOB.

    pip install -e ".[benchmarks]"        # COCO, needs Python 3.12
    python benchmarks/standard/optimizers.py --level quick

BBOB: N. Hansen and others, COCO: a platform for comparing continuous optimizers in a black-box setting,
https://github.com/numbbo/coco-experiment. All functions have the limits -5 to 5, and a known lowest value.
Every instance of a function is shifted and rotated differently.

Each of the four islands works alone, and all four together as in a mission. Random search and SciPy's
differential evolution with its usual settings are the reference. All get the same number of function calls,
and start again if they are done before. There is one run for each instance, with its own seed. The instances,
the seeds, the budgets and the settings of the islands were chosen before the first run.

The measure is that of COCO: the share of 51 targets that a run reaches, from 100 to 1e-8 above the lowest
value in equal steps on a logarithmic scale.
"""

import argparse
from functools import partial

import numpy as np
from plain_functions import ISLANDS, BudgetSpent, Counted, search
from processes import side_by_side
from scipy.optimize import differential_evolution
from scipy.stats import wilcoxon
from tables import markdown

GROUPS = {
    "separable": range(1, 6),
    "moderate condition": range(6, 10),
    "high condition": range(10, 15),
    "many minima": range(15, 20),
    "weak structure": range(20, 25),
}
FUNCTIONS = range(1, 25)
INSTANCES = range(1, 11)
SEED = 20261231
TARGETS = np.logspace(2, -8, 51)

METHODS = {
    "random search": None,
    "SciPy DE": None,
    **{name: (name,) for name in ISLANDS},
    "all four": ("DE", "GA", "PSO", "MBH"),
}
# With the confidence of PSO in its own velocity kept at 0.9, as it was until 2026-12-31. By default it falls to 0.4.
# Added after the first results. The seeds are those of the same method with the default.
CONSTANT = {f"{name}, constant confidence": name for name in ("PSO", "all four")}
METHODS |= {name: METHODS[base] for name, base in CONSTANT.items()}
# Dimensions, and function calls for each dimension
LEVELS = {"quick": ((5,), 200), "standard": ((5, 10, 20), 1000), "full": ((5, 10, 20), 10_000)}


def run(level):
    dimensions, calls = LEVELS[level]
    runs = [(d, f, i, method) for d in dimensions for f in FUNCTIONS for i in INSTANCES for method in METHODS]
    rows = side_by_side(partial(run_one, calls), runs, chunksize=8)
    return {"calls_per_dimension": calls, "seed": SEED, "rows": rows}


def run_one(calls, case):
    """The distance from the lowest value after a tenth of the budget and at its end."""
    from cocoex import BareProblem

    dimension, function, instance, method = case
    problem = BareProblem("bbob", function, dimension, instance)
    lowest, budget = problem.best_value(), calls * dimension
    counted = Counted(lambda x: problem(x) - lowest, budget, checkpoints=(budget // 10, budget))
    rng = np.random.default_rng(
        [SEED, dimension, function, instance, list(METHODS).index(CONSTANT.get(method, method))]
    )
    low, high = np.full(dimension, -5.0), np.full(dimension, 5.0)
    if method == "random search":
        random_search(counted, low, high, rng)
    elif method == "SciPy DE":
        scipy_search(counted, low, high, rng)
    else:
        pso = {"final_own_confidence": None} if method in CONSTANT else {}
        search(counted, low, high, METHODS[method], budget, rng, pso)
    return {
        "dimension": dimension,
        "function": function,
        "instance": instance,
        "method": method,
        "early": counted.history[budget // 10],
        "gap": counted.history[budget],
    }


def random_search(function, low, high, rng):
    try:
        while True:
            function(low + (high - low) * rng.random(len(low)))
    except BudgetSpent:
        return


def scipy_search(function, low, high, rng):
    try:
        while True:
            differential_evolution(function, list(zip(low, high, strict=True)), rng=rng)
    except BudgetSpent:
        return


def targets_reached(gaps):
    """Share of the targets, over all runs."""
    return np.mean(np.asarray(gaps, float)[:, None] <= TARGETS)


def report(results):
    rows = results["rows"]
    dimensions = sorted({row["dimension"] for row in rows})
    calls = results["calls_per_dimension"]
    parts = [f"Share of the targets reached after {calls} function calls for each dimension:"]
    lines = []
    for dimension in dimensions:
        for name, functions in {**GROUPS, "all": FUNCTIONS}.items():
            cells = []
            for method in METHODS:
                gaps = _gaps(rows, dimension, method, functions)
                cells.append(f"{100 * targets_reached(gaps.ravel()):.0f}%")
            lines.append([f"{dimension}-D, {name}", *cells])
    parts.append(markdown(["Functions", *METHODS], lines))

    parts.append(
        "Functions on which a method has a lower median than SciPy DE, and a higher one. In brackets those where a "
        "signed-rank test over the instances gives p < 0.05:"
    )
    lines = []
    for dimension in dimensions:
        for method in METHODS:
            if method != "SciPy DE":
                lines.append([f"{dimension}-D, {method}", *_compare(rows, dimension, method, "SciPy DE")])
    parts.append(markdown(["Method", "better", "worse"], lines))

    parts.append("The same for a confidence of PSO that falls, compared with a constant one:")
    lines = [
        [f"{dimension}-D, {method}", *_compare(rows, dimension, method, constant)]
        for dimension in dimensions
        for constant, method in CONSTANT.items()
    ]
    parts.append(markdown(["Method", "better", "worse"], lines))

    parts.append("Median distance from the lowest value, with quartiles over the instances:")
    for dimension in dimensions:
        lines = []
        for function in FUNCTIONS:
            cells = []
            for method in METHODS:
                low, middle, high = np.percentile(_gaps(rows, dimension, method, [function]), [25, 50, 75])
                cells.append(f"{middle:.1e} ({low:.0e} to {high:.0e})")
            lines.append([f"{dimension}-D, f{function}", *cells])
        parts.append(markdown(["Function", *METHODS], lines))
    return "\n\n".join(parts)


def _gaps(rows, dimension, method, functions):
    """Final distances (functions, instances)."""
    found = {
        (row["function"], row["instance"]): row["gap"]
        for row in rows
        if row["dimension"] == dimension and row["method"] == method
    }
    return np.array([[found[function, instance] for instance in INSTANCES] for function in functions])


def _compare(rows, dimension, method, reference):
    counts = np.zeros((2, 2), int)  # better and worse, all and significant
    for mine, other in zip(
        _gaps(rows, dimension, method, FUNCTIONS), _gaps(rows, dimension, reference, FUNCTIONS), strict=True
    ):
        # Below the last target there is no difference that matters
        mine, other = np.log10(np.maximum(mine, TARGETS[-1])), np.log10(np.maximum(other, TARGETS[-1]))
        difference = np.median(mine) - np.median(other)
        if difference == 0:
            continue
        side = int(difference > 0)
        counts[side, 0] += 1
        counts[side, 1] += wilcoxon(mine, other).pvalue < 0.05
    return [f"{total} ({clear})" for total, clear in counts]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--level", choices=LEVELS, default="standard")
    print(report(run(parser.parse_args().level)))
