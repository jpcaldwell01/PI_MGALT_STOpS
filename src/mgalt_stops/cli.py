"""Command line: list the missions and run one."""

import argparse
import logging
from pathlib import Path

from mgalt_stops.missions import MISSIONS, get_mission
from mgalt_stops.optimizer import RunResult, optimize
from mgalt_stops.report import format_report

log = logging.getLogger(__name__)


def main(arguments=None):
    parser = _parser()
    options = parser.parse_args(arguments)
    if options.command == "list":
        for name, mission in MISSIONS.items():
            print(f"{name:26} {mission.solver:18} {' - '.join(mission.bodies)}")
        return
    logging.basicConfig(
        level=logging.WARNING if options.quiet else logging.INFO, format="%(asctime)s %(message)s", datefmt="%H:%M:%S"
    )
    run_mission(
        options.mission,
        options.seed,
        options.parallel,
        options.workers,
        options.plots,
        options.save_plots,
        options.goal,
    )


def run_mission(
    name: str,
    seed: int | None = None,
    parallel: bool | None = None,
    workers: int | None = None,
    plots: bool = True,
    save_plots: Path | None = None,
    goal: str | None = None,
) -> RunResult:
    """Run a mission that comes with the package, print the report and show or save the plots.

    ``parallel``, ``workers`` and ``goal`` replace the settings of the mission.
    """
    mission = get_mission(name)
    if parallel is not None:
        mission.parallel = parallel
    if workers is not None:
        mission.workers = workers
    if goal is not None:
        mission.goal = goal
    return report(optimize(mission, seed), plots, save_plots)


def report(result: RunResult, plots: bool = True, save_plots: Path | None = None) -> RunResult:
    """Print the report of a run and show its plots, or save them in a folder."""
    print(format_report(result))
    if plots or save_plots:
        _plot(result, save_plots)
    return result


def _plot(result, folder):
    # Importing pyplot is slow and picks a display, so only runs with plots do it.
    import matplotlib.pyplot as plt

    from mgalt_stops.plotting import plot_result

    figures = plot_result(result)
    if folder is None:
        plt.show()
        return
    folder.mkdir(parents=True, exist_ok=True)
    for name, figure in figures.items():
        figure.savefig(folder / f"{name}.png", dpi=150)
        plt.close(figure)
    log.info("Plots saved in %s", folder.resolve())


def _parser():
    parser = argparse.ArgumentParser(prog="mgalt-stops", description="Low-thrust gravity-assist trajectory search.")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("list", help="list the missions")
    run = commands.add_parser("run", help="run a mission")
    run.add_argument("mission", choices=MISSIONS, metavar="mission", help="name from the list")
    run.add_argument("--seed", type=int, help="number that makes the run repeatable")
    mode = run.add_mutually_exclusive_group()
    mode.add_argument("--parallel", action="store_true", default=None, help="use several cores")
    mode.add_argument("--serial", dest="parallel", action="store_false", help="use one core")
    run.add_argument("--workers", type=_workers, help="number of threads (default: one per core)")
    run.add_argument(
        "--goal", choices=("cost", "propellant"), help="'propellant': closed trajectories first, then least propellant"
    )
    run.add_argument("--no-plots", dest="plots", action="store_false", help="do not show the plots")
    run.add_argument("--save-plots", type=Path, metavar="FOLDER", help="save the plots as PNG instead of showing them")
    run.add_argument("--quiet", action="store_true", help="only print the result and warnings")
    return parser


def _workers(text):
    count = int(text)
    if count < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return count
