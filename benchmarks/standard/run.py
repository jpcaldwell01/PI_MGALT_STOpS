"""All standard benchmarks with one command.

    python benchmarks/standard/run.py quick                               # minutes
    python benchmarks/standard/run.py standard --output results.json      # the numbers of the README
    python benchmarks/standard/run.py full --only optimizers missions     # hours

Prints a table that sums up everything, and then the tables of each benchmark. The JSON file holds every single
result, with the version of the package, the commit, the machine and the seeds. ``--report`` prints the tables
of such a file again.
"""

import argparse
import json
import os
import platform
import subprocess
import time
from datetime import UTC, datetime
from importlib.metadata import version
from importlib.util import find_spec
from pathlib import Path

import earth_mars_jupiter
import flybys
import numpy as np
import optimizers
import propagators
import tops
import transfers
from tables import markdown

BENCHMARKS = {
    "propagators": propagators,
    "transfers": transfers,
    "flybys": flybys,
    "tops": tops,
    "optimizers": optimizers,
    "missions": earth_mars_jupiter,
}
LEVELS = ("quick", "standard", "full")
SOLVER_TOLERANCE = 1e-11
PACKAGES = ("numpy", "scipy", "numba", "coco-experiment")


def seeds(level):
    return {
        "tops": {"first": tops.FIRST_SEED, "count": tops.LEVELS[level][1]},
        "optimizers": {
            "seed": [optimizers.SEED, "dimension", "function", "instance", "number of the method"],
            "instances": list(optimizers.INSTANCES),
        },
        "missions": {"first": earth_mars_jupiter.FIRST_SEED, "count": earth_mars_jupiter.LEVELS[level][1]},
    }


def machine():
    return {
        "processor": _processor(),
        "logical_cores": os.cpu_count(),
        "system": f"{platform.system()} {platform.release()} ({platform.machine()})",
        "python": platform.python_version(),
        "packages": {name: version(name) for name in PACKAGES if name != "coco-experiment" or find_spec("cocoex")},
    }


def _processor():
    """Name of the processor, or what Python knows about it."""
    try:
        if platform.system() == "Windows":
            import winreg

            with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as key:
                return winreg.QueryValueEx(key, "ProcessorNameString")[0].strip()
        if platform.system() == "Darwin":
            return _output("sysctl", "-n", "machdep.cpu.brand_string")
        for line in Path("/proc/cpuinfo").read_text(encoding="utf-8").splitlines():
            if line.startswith(("model name", "Model")):  # the second one is what a Raspberry Pi says
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor()


def commit():
    """The commit, and whether files of the repository have changed since."""
    try:
        changed = _output("git", "status", "--porcelain", "--untracked-files=no")
        return _output("git", "rev-parse", "HEAD") + (" with changes" if changed else "")
    except (OSError, subprocess.CalledProcessError):
        return None


def _output(*command):
    folder = Path(__file__).parent
    return subprocess.run(command, cwd=folder, capture_output=True, text=True, check=True).stdout.strip()


def run(level, names):
    record = {
        "level": level,
        "started": datetime.now(UTC).isoformat(timespec="seconds"),
        "package": version("pi-mgalt-stops"),
        "commit": commit(),
        "machine": machine(),
        "seeds": {name: value for name, value in seeds(level).items() if name in names},
        "seconds": {},
        "results": {},
    }
    for name in names:
        print(f"Running {name} ...", flush=True)
        start = time.perf_counter()
        record["results"][name] = BENCHMARKS[name].run(level)
        record["seconds"][name] = round(time.perf_counter() - start, 1)
    return json.loads(json.dumps(record))  # what a file would hold: lists instead of tuples


def summary(record):
    """One table with the main result of each benchmark."""
    results, rows = record["results"], []
    if "propagators" in results:
        rows += _summarize_propagators(results["propagators"]["rows"])
    if "transfers" in results:
        cases = results["transfers"]["circle_to_circle"]
        gap = max(abs(row["found"]["time"] - row["published"]["time"]) for row in cases)
        rows.append(
            [f"{len(cases)} fastest transfers (Quarta)", "largest error of the time", "4 decimals", f"{gap:.0e}"]
        )
        name, published, found = results["transfers"]["earth_mars"][0]
        rows.append([name, "radius", f"{published:g}", f"{found:.6g}"])
    if "flybys" in results:
        for name, published, found in results["flybys"]:
            if "published periapsis" not in name:
                rows.append([*name.split(": "), f"{published:g}", f"{found:.4g}"])
    if "tops" in results:
        rows += _summarize_tops(results["tops"])
    if "optimizers" in results:
        rows += _summarize_optimizers(results["optimizers"])
    if "missions" in results:
        rows += _summarize_missions(results["missions"]["rows"])
    return markdown(["Benchmark", "measure", "published or reference", "this package"], rows)


def _summarize_propagators(rows):
    def chosen(integrator, detest):
        return [
            row
            for row in rows
            if row["integrator"] == integrator
            and row["tolerance"] == SOLVER_TOLERANCE
            and (len(row["problem"]) == 2) == detest
        ]

    own, scipy = chosen("package", True), chosen("DOP853", True)

    def described(chosen_rows):
        calls = np.median([row["calls"] for row in chosen_rows])
        return f"{max(row['error'] for row in chosen_rows):.0e}, {calls:.0f}"

    name, measure = f"{len(own)} DETEST problems", "largest error, median function calls"
    lines = [[name, measure, f"{described(scipy)} (SciPy DOP853)", described(own)]]
    for row, other in zip(chosen("package", False), chosen("DOP853", False), strict=True):
        lines.append([row["problem"], "error", f"{other['error']:.0e} (SciPy DOP853)", f"{row['error']:.0e}"])
    return lines


def _summarize_tops(rows):
    lines = []
    segments = max(row["segments"] for row in rows)
    for name, problem in tops.published().items():
        masses = [
            row["mass"]
            for row in rows
            if (row["problem"], row["segments"]) == (name, segments) and row["gap"] <= tops.LARGEST_GAP
        ]
        best = f"{max(masses):.4f}" if masses else "-"
        lines.append([f"TOPS {name}, {segments} segments", "final mass", f"{problem['mass'][str(segments)]:.4f}", best])
    return lines


def _summarize_optimizers(results):
    rows, lines = results["rows"], []
    for dimension in sorted({row["dimension"] for row in rows}):
        share = {
            method: 100
            * optimizers.targets_reached(
                [row["gap"] for row in rows if (row["dimension"], row["method"]) == (dimension, method)]
            )
            for method in optimizers.METHODS
        }
        reference = ", ".join(f"{name} {share.pop(name):.0f}%" for name in ("random search", "SciPy DE"))
        own = ", ".join(f"{name} {value:.0f}%" for name, value in share.items())
        calls = results["calls_per_dimension"] * dimension
        lines.append([f"COCO/BBOB, {dimension}-D, {calls:,} calls", "targets reached", reference, own])
    return lines


def _summarize_missions(rows):
    gallop = earth_mars_jupiter.published()["solutions"]["GALLOP"]
    lines = []
    for variant in earth_mars_jupiter.VARIANTS:
        found = [row for row in rows if row["variant"] == variant and "departure" in row]
        departure, years, propellant = (
            np.median([row[key] for row in found]) for key in ("departure", "years", "propellant")
        )
        lines.append(
            [
                f"Earth-Mars-Jupiter, {variant}",
                "launch, years, propellant",
                f"{gallop['departure']}, {gallop['years']}, {100 * gallop['propellant']:.1f}% (GALLOP)",
                f"{earth_mars_jupiter.day(departure)}, {years:.2f}, {100 * propellant:.1f}%",
            ]
        )
    return lines


def report(record):
    computer = record["machine"]
    seconds = ", ".join(f"{name} {value:.0f} s" for name, value in record["seconds"].items())
    parts = [
        f"Level {record['level']}, version {record['package']}, commit {record['commit']}, {record['started']}.",
        f"{computer['processor']}, {computer['logical_cores']} logical cores, {computer['system']}, "
        f"Python {computer['python']}. Time: {seconds}.",
        summary(record),
    ]
    for name, results in record["results"].items():
        parts += [f"## {name.capitalize()}", BENCHMARKS[name].report(results)]
    return "\n\n".join(parts)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("level", nargs="?", choices=LEVELS, default="quick")
    parser.add_argument("--only", nargs="+", choices=BENCHMARKS, default=list(BENCHMARKS), metavar="BENCHMARK")
    parser.add_argument("--output", type=Path, help="JSON file for all results")
    parser.add_argument("--report", type=Path, help="print the tables of this JSON file, and run nothing")
    arguments = parser.parse_args()
    if arguments.report:
        record = json.loads(arguments.report.read_text(encoding="utf-8"))
    else:
        if "optimizers" in arguments.only and find_spec("cocoex") is None:
            parser.error('the optimizers need COCO: pip install -e ".[benchmarks]" (Python 3.12), or leave them out')
        record = run(arguments.level, arguments.only)
    if arguments.output:
        arguments.output.write_text(json.dumps(record), encoding="utf-8")
    print(report(record))


if __name__ == "__main__":
    main()
