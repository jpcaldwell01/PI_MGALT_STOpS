"""Time of one trajectory evaluation, for all solvers and 1, 2 and 5 legs.

    python benchmarks/evaluation.py                # all cases, serial and on all cores
    python benchmarks/evaluation.py --members 50   # fewer members, for slow versions of the code
    python benchmarks/evaluation.py --profile indirect_2

The members are random and the same in every run. The first evaluation is listed apart, because it
includes compiling or loading the compiled code.
"""

import argparse
import cProfile
import pstats
import time
from dataclasses import replace

import numpy as np

from mgalt_stops.islands.population import random_members
from mgalt_stops.missions import get_mission
from mgalt_stops.presets import THRUST
from mgalt_stops.problem import build_problem, evaluate, evaluate_all
from mgalt_stops.solvers.setup import DIRECT


def missions():
    """{name: mission} with the solver and the number of legs in the name."""
    indirect = {1: get_mission("custom"), 2: get_mission("demo_short"), 5: get_mission("EVMVEJ_IN")}
    direct = {legs: replace(m, solver=DIRECT, thrust=THRUST["Yam-GALLOP"]) for legs, m in indirect.items()}
    direct[2] = get_mission("MGALT_STOpS_T2_DIR_SHORT")
    forward = {
        "lt_indirect": get_mission("LT_STOpS_IN_SHORT"),
        "lt_direct": get_mission("LT_STOpS_DIR_SHORT"),
        "lt_solar": get_mission("LT_STOpS_DIR_SOLAR"),
    }
    return forward | {
        f"{solver}_{legs}": m
        for solver, all_ in (("indirect", indirect), ("direct", direct))
        for legs, m in all_.items()
    }


def seconds(function, *arguments):
    """How long a call takes [s]."""
    start = time.perf_counter()
    function(*arguments)
    return time.perf_counter() - start


def one_by_one(problem, members):
    """Evaluate members one after the other, as the searches of MBH do."""
    for member in members:
        evaluate(problem, member)


def prepare(mission, count):
    """A mission for one core, and ``count`` random members of it."""
    problem = build_problem(replace(mission, parallel=False))
    return problem, random_members(problem, np.random.default_rng(1), count)


def run(cases, count):
    """Print the table with the time of every case."""
    print(f"{'case':12}{'first [ms]':>12}{'single [ms]':>13}{'serial [1/s]':>14}{'parallel [1/s]':>16}")
    for name, mission in cases.items():
        problem, members = prepare(mission, count)
        first = seconds(evaluate, problem, members[0])
        single = seconds(one_by_one, problem, members) / count
        serial = seconds(evaluate_all, problem, members.copy()) / count
        problem.mission.parallel = True
        evaluate_all(problem, members[:8].copy())  # starts the workers
        parallel = seconds(evaluate_all, problem, members.copy()) / count
        print(f"{name:12}{first * 1e3:12.1f}{single * 1e3:13.3f}{1 / serial:14.0f}{1 / parallel:16.0f}", flush=True)


def profile(mission, count):
    """Print in which functions the time goes. Compiled functions count as one."""
    problem, members = prepare(mission, count)
    evaluate(problem, members[0])
    profiler = cProfile.Profile()
    profiler.runcall(one_by_one, problem, members)
    pstats.Stats(profiler).sort_stats("tottime").print_stats(15)


def main():
    """Read the command line."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--members", type=int, default=1000)
    parser.add_argument("--profile", choices=missions(), metavar="CASE")
    arguments = parser.parse_args()
    if arguments.profile:
        profile(missions()[arguments.profile], arguments.members)
    else:
        run(missions(), arguments.members)


if __name__ == "__main__":
    main()
