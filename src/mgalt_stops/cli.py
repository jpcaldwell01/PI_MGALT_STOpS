"""Command line: list the missions and run one."""

import argparse
import logging
import os
import sys
import tempfile
from contextlib import nullcontext
from pathlib import Path

from mgalt_stops.ephemeris.download import FIRST_YEAR, LAST_YEAR, planet_file
from mgalt_stops.missions import MISSIONS, get_mission
from mgalt_stops.monitoring import LivePage, Monitor, TerminalView, can_rewrite_lines, combine
from mgalt_stops.optimizer import RunResult, optimize
from mgalt_stops.progress import ProgressCallback, log_progress
from mgalt_stops.report import format_report

log = logging.getLogger(__name__)

WITHOUT_WINDOWS = ("agg", "cairo", "pdf", "pgf", "ps", "svg", "template")  # backends of Matplotlib that only save
INTERRUPTED = 130  # exit code that shells use for Ctrl+C
NO_DISPLAY = "There is no display, so the plots cannot be shown. --save-plots FOLDER saves them instead."


def main(arguments=None):
    """Run the command line. ``arguments`` is a list of words, by default those that the program was started with."""
    parser = _parser()
    options = parser.parse_args(arguments)
    if options.command == "list":
        for name, mission in MISSIONS.items():
            print(f"{name:26} {mission.solver:18} {' - '.join(mission.bodies)}")
        return
    if options.command == "planet-data":
        logging.basicConfig(level=logging.INFO, format="%(message)s")
        try:
            print(f"Planet positions for {FIRST_YEAR} to {LAST_YEAR}: {planet_file()}")
        except ConnectionError as error:
            parser.exit(1, f"{parser.prog}: error: {error}\n")
        return
    try:  # before the run, which can take hours
        _check_folder(options.save_plots)
        if options.live_page:
            LivePage(options.live_page, get_mission(options.mission))  # the run does the same again
    except OSError as error:
        parser.error(f"cannot write to {error.filename2 or error.filename}: {error.strerror}")
    live = options.progress == "live" or (options.progress == "auto" and can_rewrite_lines(sys.stderr))
    view = TerminalView(sys.stderr) if live and not options.quiet else None
    logging.basicConfig(
        level=logging.WARNING if options.quiet else logging.INFO,
        format="%(asctime)s %(message)s",
        datefmt="%H:%M:%S",
        stream=view or sys.stderr,
    )
    try:
        run_mission(
            options.mission,
            options.seed,
            options.parallel,
            options.workers,
            options.plots,
            options.save_plots,
            options.goal,
            options.plot_format,
            view or log_progress,
            options.live_page,
        )
    except KeyboardInterrupt:  # the monitors have shown their last state already
        print("Stopped with Ctrl+C. There is no result.", file=sys.stderr)
        sys.exit(INTERRUPTED)


def _check_folder(folder):
    """Make the folder, and fail if no file can be written there."""
    if folder is not None:
        folder.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=folder):
            pass


def run_mission(
    name: str,
    seed: int | None = None,
    parallel: bool | None = None,
    workers: int | None = None,
    plots: bool = True,
    save_plots: Path | None = None,
    goal: str | None = None,
    plot_format: str = "png",
    on_progress: ProgressCallback = log_progress,
    live_page: Path | None = None,
) -> RunResult:
    """Run a mission that comes with the package, print the report and show or save the plots.

    ``parallel``, ``workers`` and ``goal`` replace the settings of the mission. ``live_page`` is a file for
    ``LivePage``.
    """
    mission = get_mission(name)
    if parallel is not None:
        mission.parallel = parallel
    if workers is not None:
        mission.workers = workers
    if goal is not None:
        mission.goal = goal
    if plots and not save_plots and not has_display():
        log.warning("%s", NO_DISPLAY)  # now, as the run can take hours
    return report(_watch(mission, seed, on_progress, live_page), plots, save_plots, plot_format)


def _watch(mission, seed, on_progress, live_page):
    """Run the mission with its monitors, and finish them also if the run is stopped."""
    with on_progress if isinstance(on_progress, Monitor) else nullcontext():
        if live_page is None:
            return optimize(mission, seed, on_progress)
        with LivePage(live_page, mission) as page:
            log.info("Live page: open %s in a browser", page.file.resolve().as_uri())
            result = optimize(mission, seed, combine(on_progress, page))
            page.finish(result)
            return result


def report(
    result: RunResult, plots: bool = True, save_plots: Path | None = None, plot_format: str = "png"
) -> RunResult:
    """Print the report of a run and show its plots, or save them in a folder."""
    print(format_report(result))
    # Importing Matplotlib is slow, so only runs with plots do it
    if save_plots:
        from mgalt_stops.plotting import save_plots as save

        save(result, save_plots, plot_format)
        log.info("Plots saved in %s", Path(save_plots).resolve())
    elif plots:
        _show(result)
    return result


def _show(result):
    """Open the plots in windows, if there can be any."""
    import matplotlib.pyplot as plt

    from mgalt_stops.plotting import plot_result

    if plt.get_backend().lower() in WITHOUT_WINDOWS:
        log.warning("%s", NO_DISPLAY)
        return
    plot_result(result)
    plt.show()


def has_display() -> bool:
    """Whether windows can open, as far as one can tell without Matplotlib. Only Linux can be without a display."""
    backend = os.environ.get("MPLBACKEND", "").lower()
    if backend in WITHOUT_WINDOWS:
        return False
    screen = os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY")
    return bool(backend or screen or not sys.platform.startswith("linux"))


def _parser():
    parser = argparse.ArgumentParser(prog="mgalt-stops", description="Low-thrust gravity-assist trajectory search.")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("list", help="list the missions")
    commands.add_parser(
        "planet-data",
        help="download the planet positions for missions before 1970 or after 2030. A run does this by itself when it "
        "needs them, so this is for computers that will have no internet then",
    )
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
    run.add_argument("--save-plots", type=Path, metavar="FOLDER", help="save the plots instead of showing them")
    run.add_argument("--plot-format", choices=("png", "pdf", "svg"), default="png", help="of the saved plots")
    run.add_argument(
        "--progress",
        choices=("auto", "live", "log"),
        default="auto",
        help="'live': one line that is always up to date; 'log': a line for each step; 'auto': live in a terminal, and "
        "log if the output goes to a file",
    )
    run.add_argument(
        "--live-page", type=Path, metavar="FILE", help="also write the state of the run to this HTML file all the time"
    )
    run.add_argument("--quiet", action="store_true", help="only print the result and warnings")
    return parser


def _workers(text):
    count = int(text)
    if count < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return count
