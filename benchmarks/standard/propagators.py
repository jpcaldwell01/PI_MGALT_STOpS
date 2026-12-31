"""Work and precision of the package's integrator, next to DOP853 and LSODA of SciPy.

    python benchmarks/standard/propagators.py                 # medians over all problems, and four in detail
    python benchmarks/standard/propagators.py --level full    # every problem in detail

All three get the same compiled equations and the same tolerance, relative and absolute. The error is the
largest one of all variables at the end, divided by 1 + abs(value). The package counts one function call
for each new slope, as SciPy does. The times show what a caller waits. They say little about the methods:
SciPy calls the equations from Python, which takes much longer than the equations themselves.
"""

import argparse
import time

import numpy as np
from ode_problems import arenstorf_problem, derivative, detest_problems, kepler_problem, solve
from scipy.integrate import solve_ivp
from tables import markdown

TOLERANCES = (1e-3, 1e-5, 1e-7, 1e-9, 1e-11, 1e-13)
INTEGRATORS = ("package", "DOP853", "LSODA")
DETAILED = ("C5", "D5", "E2", "Arenstorf")
REPEATS = {"quick": 1, "standard": 5, "full": 25}  # the shortest time of these counts


def run(level):
    problems = [*detest_problems(), arenstorf_problem(), kepler_problem(0.99, end=20.0)]
    rows = []
    for problem in problems:
        for integrator in INTEGRATORS:
            _integrate(integrator, problem, 1e-3)  # compile or load the equations
            for tolerance in TOLERANCES:
                rows.append(measure(integrator, problem, tolerance, REPEATS[level]))
    detailed = [problem.name for problem in problems] if level == "full" else list(DETAILED)
    return {"detailed": detailed, "rows": rows}


def measure(integrator, problem, tolerance, repeats):
    seconds = []
    for _ in range(repeats):
        start = time.perf_counter()
        state, calls = _integrate(integrator, problem, tolerance)
        seconds.append(time.perf_counter() - start)
    error = None
    if state is not None:
        error = float(np.max(np.abs(state - problem.expected) / (1 + np.abs(problem.expected))))
    return {
        "problem": problem.name,
        "integrator": integrator,
        "tolerance": tolerance,
        "error": error,
        "calls": calls,
        "seconds": min(seconds),
    }


def _integrate(integrator, problem, tolerance):
    if integrator == "package":
        return solve(problem, tolerance)
    result = solve_ivp(
        lambda t, y: derivative(problem.equations, t, y),
        (0.0, problem.end),
        problem.start,
        method=integrator,
        rtol=tolerance,
        atol=tolerance,
    )
    return (result.y[:, -1] if result.success else None), result.nfev


def report(results):
    rows = results["rows"]
    names = list(dict.fromkeys(row["problem"] for row in rows))
    parts = [f"Median over all {len(names)} problems, and the largest error of any:", _table(rows)]
    for name in results["detailed"]:
        parts += [f"{name}:", _table([row for row in rows if row["problem"] == name])]
    return "\n\n".join(parts)


def _table(rows):
    single = len({row["problem"] for row in rows}) == 1
    header = ["tolerance"]
    for integrator in INTEGRATORS:
        header += [f"{integrator}: error", *([] if single else ["largest"]), "calls", "time [ms]"]
    lines = []
    for tolerance in TOLERANCES:
        line = [f"{tolerance:.0e}"]
        for integrator in INTEGRATORS:
            chosen = [r for r in rows if r["integrator"] == integrator and r["tolerance"] == tolerance]
            errors = [row["error"] for row in chosen]
            failed = sum(error is None for error in errors)
            if failed == len(errors):
                line += ["failed", *([] if single else ["failed"]), "", ""]
                continue
            line.append(f"{np.median([error for error in errors if error is not None]):.1e}")
            if not single:
                worst = f"{max(error for error in errors if error is not None):.1e}"
                line.append(worst + (f", {failed} failed" if failed else ""))
            line += [f"{np.median([row['calls'] for row in chosen]):.0f}"]
            line += [f"{1000 * np.median([row['seconds'] for row in chosen]):.3g}"]
        lines.append(line)
    return markdown(header, lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--level", choices=REPEATS, default="standard")
    print(report(run(parser.parse_args().level)))
