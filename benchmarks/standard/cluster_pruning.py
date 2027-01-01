"""How much memory cluster pruning needs, and ways to need less.

    python benchmarks/standard/cluster_pruning.py collect    # dates of real runs, just before they are pruned
    python benchmarks/standard/cluster_pruning.py measure    # memory, time and boxes of each way
    python benchmarks/standard/cluster_pruning.py report

Every result is a line in ``results/cluster_pruning/*.jsonl`` as soon as it is there. A command that was stopped goes on
where it was. The ways are in ``clusters.py``. Seeds were chosen before the first run.

Results of 2026-12-31: with the long presets and five legs, a list of all pairs takes 7 to 23 GB, and 0.7 to 2.5 GB with
equal members merged. ``find_clusters`` of the package and ``grid`` take less than 40 MB, with the same labels.
Two groups with the same launch dates took ``find_clusters`` 15 s, and 0.06 s with the widest date first.

Memory is measured in a process of its own for each way: its highest peak, above what was in use just before. If
starting the process took more, that is the peak, so small values are upper bounds.
"""

import argparse
import json
import os
import subprocess
import sys
import time
from dataclasses import replace
from pathlib import Path

import clusters
import numpy as np
from sklearn.neighbors import KDTree
from tables import markdown, spread

from mgalt_stops.islands import de
from mgalt_stops.missions import get_mission
from mgalt_stops.optimizer import optimize

RESULTS = Path(__file__).parents[2] / "results" / "cluster_pruning"
WORKERS = 4
FIRST_SEED = 5001  # of the dates
MISSIONS = {  # and the number of seeds
    "MGALT_STOpS_T2_DIR_SHORT": 10,
    "MGALT_STOpS_T2_IN_SHORT": 10,
    "MGALT_STOpS_T2_DIR_LONG": 3,
    "MGALT_STOpS_T2_IN_LONG": 3,
    "EVMVEJ_IN": 2,
}
POPULATIONS = (75, 150, 300, 600, 1200)  # of the short direct mission, for the growth
TIGHT = (5_000, 10_000, 20_000, 40_000, 81_000, 200_000)  # different members within a few days
HARD = ["groups-81000", *(f"cube-81000-{width}" for width in (4, 7.5, 15, 30, 60))]  # for the exact ways
MOST_PAIRS = 2.5e8  # 2 GB, more is not tried on a computer somebody works with
MOST_VISITS = 1e10  # pairs the KD-tree goes through, in several minutes

BEFORE, PACKAGE = "scikit-learn, as before", "find_clusters of the package"
WIDEST = "find_clusters, widest date first"
LABELS = {
    BEFORE: clusters.all_pairs,
    "single precision": clusters.all_pairs_single_precision,
    "unique points": clusters.unique_points,
    "chunks of a KD-tree": clusters.chunks,
    PACKAGE: clusters.package,
    WIDEST: clusters.widest_first,
    "grid": clusters.grid,
}
BOXES = {
    "each variable alone": lambda points, population: clusters.per_variable(points),
    "last 5 generations": clusters.last_generations,
    "sample of 5,000": lambda points, population: clusters.sample(points),
}


def find_box(way, points, population):
    if way in LABELS:
        return clusters.box(points, LABELS[way](points))
    return BOXES[way](points, population)


# --- Files ---


def read(name):
    path = RESULTS / f"{name}.jsonl"
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()] if path.exists() else []


def append(name, row):
    RESULTS.mkdir(parents=True, exist_ok=True)
    with (RESULTS / f"{name}.jsonl").open("a", encoding="utf-8") as file:
        file.write(json.dumps(row) + "\n")


# --- Dates of real runs ---


class Collected(Exception):
    pass


def collect():
    cases = [(m, None, s) for m, seeds in MISSIONS.items() for s in range(FIRST_SEED, FIRST_SEED + seeds)]
    cases += [("MGALT_STOpS_T2_DIR_SHORT", population, FIRST_SEED) for population in POPULATIONS]
    (RESULTS / "dates").mkdir(parents=True, exist_ok=True)
    for case in cases:
        if not _file(case).exists():
            collect_one(case)
            print("collected", _file(case).stem, flush=True)


def _file(case):
    mission, population, seed = case
    return RESULTS / "dates" / f"{mission}{f'-{population}' if population else ''}-{seed}.npz"


def collect_one(case):
    name, population, seed = case
    mission = replace(get_mission(name), parallel=True, workers=WORKERS)
    if population:
        mission = replace(mission, de=replace(mission.de, population=population))

    def keep(problem, dates):
        points = dates[:, : problem.setup.legs + 1]
        np.savez_compressed(_file(case), points=points, population=problem.mission.de.population)
        raise Collected

    original, de.prune_to_clusters = de.prune_to_clusters, keep
    try:
        optimize(mission, seed=seed, on_progress=lambda progress: None)
    except Collected:
        pass
    finally:
        de.prune_to_clusters = original


def tight(count):
    """The worst case for unique points: all different, and all within a few days."""
    return np.random.default_rng(count).normal((2459500, 850, 1350), 1.0, (count, 3))


def two_groups(count):
    """Two groups with the same launch dates and other times of flight, so that sorting by launch does not part them."""
    points = tight(count)
    points[::2, 1] += 100
    return points


def cube(count, width):
    """Different members spread evenly over ``width`` days in each of six dates."""
    return np.random.default_rng(count).uniform(0, width, (count, 6)) + np.r_[2459000, np.zeros(5)]


def load(source):
    if source.startswith("cube-"):
        _, count, width = source.split("-")
        return cube(int(count), float(width)), int(count) // 100
    if source.startswith("groups-"):
        points = two_groups(int(source.removeprefix("groups-")))
        return points, max(1, len(points) // 100)
    if source.startswith("tight-"):
        points = tight(int(source.removeprefix("tight-")))
        return points, max(1, len(points) // 100)
    with np.load(RESULTS / "dates" / f"{source}.npz") as file:
        return file["points"], int(file["population"])


# --- Memory and time ---


def memory():
    """What this process uses now, and the most it has used so far, in bytes."""
    if sys.platform != "win32":
        import resource

        pages = int(Path("/proc/self/statm").read_text().split()[1])
        return pages * os.sysconf("SC_PAGE_SIZE"), resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
    import ctypes
    from ctypes import wintypes

    class Counters(ctypes.Structure):
        _fields_ = [
            ("size", wintypes.DWORD),
            ("faults", wintypes.DWORD),
            *[(f"field_{i}", ctypes.c_size_t) for i in range(6)],
            ("now", ctypes.c_size_t),
            ("peak", ctypes.c_size_t),
        ]

    counters = Counters(size=ctypes.sizeof(Counters))
    current = ctypes.windll.kernel32.GetCurrentProcess
    current.restype = wintypes.HANDLE
    information = ctypes.windll.psapi.GetProcessMemoryInfo
    information.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]
    information(current(), ctypes.byref(counters), counters.size)
    return counters.now, counters.peak


def measure():
    sources = sorted(path.stem for path in (RESULTS / "dates").glob("*.npz")) + [f"tight-{n}" for n in TIGHT] + HARD
    sizes = {row["source"]: row for row in read("sizes")}
    for source in sources:
        if source not in sizes:
            sizes[source] = _size(source)
            append("sizes", sizes[source])
    done = {(row["source"], row["way"]) for row in read("measured")}
    for source in sources:
        for way in (PACKAGE, WIDEST, "grid") if source in HARD else [*LABELS, *BOXES]:
            listed = sizes[source][
                "pairs" if way in (BEFORE, "single precision", "chunks of a KD-tree") else "unique_pairs"
            ]
            lists_pairs = way in (BEFORE, "single precision", "unique points")
            slow = way == "chunks of a KD-tree" and listed > MOST_VISITS
            if (source, way) in done or slow or (lists_pairs and listed > MOST_PAIRS):
                continue
            command = [sys.executable, __file__, "one", "--source", source, "--way", way]
            append("measured", json.loads(subprocess.run(command, capture_output=True, text=True, check=True).stdout))
        print("measured", source, flush=True)


def _size(source):
    points, population = load(source)
    unique = np.unique(points, axis=0)
    return {
        "source": source,
        "population": population,
        "points": len(points),
        "columns": points.shape[1],
        "unique": len(unique),
        "pairs": _pairs(points),
        "unique_pairs": _pairs(unique),
    }


def _pairs(points):
    tree = KDTree(points)
    return sum(
        int(tree.query_radius(points[i : i + 2000], clusters.RADIUS, count_only=True).sum())
        for i in range(0, len(points), 2000)
    )


def measure_one(source, way):
    points, population = load(source)
    warm_up = np.random.default_rng(1).normal(0, 20, (300, points.shape[1]))
    find_box(way, warm_up, 30)  # compiles and starts threads
    before = memory()[0]
    started = time.perf_counter()
    found, low, high = find_box(way, points, population)
    seconds = time.perf_counter() - started
    row = {"source": source, "way": way, "seconds": seconds, "megabytes": (memory()[1] - before) / 1e6}
    return row | {
        "clusters": found,
        "low": None if low is None else low.tolist(),
        "high": None if high is None else high.tolist(),
    }


REFERENCE = PACKAGE


# --- Tables ---


def report():
    sizes = {row["source"]: row for row in read("sizes")}
    measured = {(row["source"], row["way"]): row for row in read("measured")}
    groups = {}
    for source in sizes:
        groups.setdefault(
            source if source.startswith(("tight-", "groups-", "cube-")) else source.rsplit("-", 1)[0], []
        ).append(source)
    groups = dict(
        sorted(
            groups.items(),
            key=lambda item: (item[0].startswith(("tight", "groups", "cube")), sizes[item[1][0]]["points"]),
        )
    )
    print("Members given to the pruning, medians over the seeds:\n")
    print(
        markdown(
            ["Dates", "seeds", "members", "dates each", "different", "pairs", "pairs of different"],
            [
                [
                    name,
                    len(sources),
                    *(
                        f"{np.median([sizes[s][key] for s in sources]):,.0f}"
                        for key in ("points", "columns", "unique", "pairs", "unique_pairs")
                    ),
                ]
                for name, sources in groups.items()
            ],
        )
    )
    for key, title in (("megabytes", "Largest peak of memory [MB]"), ("seconds", "Median time [s]")):
        lines = []
        for name, sources in groups.items():
            line = [name]
            for way in [*LABELS, *BOXES]:
                values = [measured[s, way][key] for s in sources if (s, way) in measured]
                value = (max if key == "megabytes" else np.median)(values) if len(values) == len(sources) else None
                line.append("not tried" if value is None else f"{value:,.0f}" if key == "megabytes" else f"{value:.2f}")
            lines.append(line)
        print(f"\n{title}:\n")
        print(markdown(["Dates", *LABELS, *BOXES], lines))
    print(f"\nBoxes compared with those of '{REFERENCE}', which has the labels of scikit-learn:\n")
    lines = []
    for way in [*LABELS, *BOXES]:
        if way == REFERENCE:
            continue
        pairs = [
            (measured[s, REFERENCE], measured[s, way])
            for s in sizes
            if (s, way) in measured and (s, REFERENCE) in measured
        ]
        same = sum(a["low"] == b["low"] and a["high"] == b["high"] for a, b in pairs)
        sizes_of_box = [
            np.mean(np.subtract(b["high"], b["low"]) / np.subtract(a["high"], a["low"]))
            for a, b in pairs
            if a["clusters"] and b["clusters"] and np.all(np.subtract(a["high"], a["low"]) > 0)
        ]
        lines.append([way, f"{same} of {len(pairs)}", spread(sizes_of_box, "{:.2f}")])
    print(markdown(["Way", "same box", "mean width against it"], lines))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["collect", "measure", "one", "report"])
    parser.add_argument("--source")
    parser.add_argument("--way")
    chosen = parser.parse_args()
    if chosen.command == "one":
        print(json.dumps(measure_one(chosen.source, chosen.way)))
    else:
        globals()[chosen.command]()
