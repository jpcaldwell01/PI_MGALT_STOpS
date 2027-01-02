"""Command line: list the missions, run one, or show the map of the repository."""

import argparse
import copy
import logging
import os
import sys
import tempfile
import traceback
from contextlib import nullcontext
from functools import partial
from pathlib import Path

from mgalt_stops import __version__
from mgalt_stops.config import Mission
from mgalt_stops.ephemeris.download import FIRST_YEAR, LAST_YEAR, planet_file
from mgalt_stops.export import save_json
from mgalt_stops.missions import MISSIONS, get_mission, load_mission
from mgalt_stops.monitoring import LivePage, Monitor, TerminalView, can_rewrite_lines, combine
from mgalt_stops.optimizer import RunResult, optimize
from mgalt_stops.pages import REPOSITORY_MAP, open_page
from mgalt_stops.progress import ProgressCallback, log_progress
from mgalt_stops.report import format_report
from mgalt_stops.starter import __file__ as starter_file
from mgalt_stops.viewer import write_viewer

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
        except OSError as error:
            parser.exit(1, f"{parser.prog}: error: {error}\n")
        return
    if options.command == "map":
        _show_map(options.file, parser)
        return
    if options.command == "new":
        _write_starter(options.file, parser)
        return
    mission = _chosen_mission(options, parser)
    try:  # before the run, which can take hours
        _check_folder(options.save_plots)
        for file in filter(None, (options.json, options.view)):
            _check_folder(file.parent)
            if file.is_dir():
                parser.error(f"cannot write to {file}: it is a folder")
        if options.live_page:
            LivePage(options.live_page, mission)  # the run does the same again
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
        result = run_mission(
            mission,
            options.seed,
            plots=options.plots and not options.view,  # the page would have to wait for the windows
            save_plots=options.save_plots,
            plot_format=options.plot_format,
            on_progress=view or log_progress,
            live_page=options.live_page,
        )
        if options.json:
            save_json(result, options.json, options.seed)
        if options.view:
            _show_page(write_viewer(result, options.view, options.seed))
    except KeyboardInterrupt:  # the monitors have shown their last state already
        print("Stopped with Ctrl+C. There is no result.", file=sys.stderr)
        sys.exit(INTERRUPTED)


def _write_starter(file, parser):
    """Write the file of a new mission, but never over another one."""
    if file.suffix != ".py":
        parser.error(f"the name of the file must end in .py, such as {file.stem or 'my_mission'}.py")
    quoted = '"{}"' if " " in str(file) else "{}"
    text = Path(starter_file).read_text(encoding="utf-8").replace("THIS_FILE", quoted.format(file.name))
    try:
        with open(file, "x", encoding="utf-8") as new:
            new.write(text)
    except FileExistsError:
        parser.error(f"{file} exists already. Choose another name")
    except OSError as error:
        parser.error(f"cannot write to {file}: {error.strerror}")
    print(f"Wrote {file}. Change the mission in it, then: mgalt-stops run {quoted.format(file)}")


def _chosen_mission(options, parser):
    """The mission of the command line with its changes. Ends the program if something is wrong with it."""
    name = options.mission
    if name not in MISSIONS and not name.endswith(".py"):
        parser.error(f"there is no mission {name!r}. 'mgalt-stops list' shows all, and a file of your own ends in .py")
    if name not in MISSIONS and not Path(name).is_file():
        parser.error(f"there is no file {name}. 'mgalt-stops new {name}' makes one")
    try:
        mission = get_mission(name) if name in MISSIONS else load_mission(name)
        for option in ("parallel", "workers", "goal"):
            if getattr(options, option) is not None:
                setattr(mission, option, getattr(options, option))
        mission.validate()
    except Exception as error:  # the file can hold any mistake
        reason = error.msg if isinstance(error, SyntaxError) else str(error) or type(error).__name__
        parser.error(f"{name}{_line_of(error, name)}: {reason}")
    return mission


def _line_of(error, file):
    """', line 12' if the error comes from that line of the file."""
    lines = [frame.lineno for frame in traceback.extract_tb(error.__traceback__) if frame.filename == file]
    if isinstance(error, SyntaxError) and error.filename == file:
        lines = [error.lineno]
    return f", line {lines[-1]}" if lines else ""


def _show_map(copy_to, parser):
    """Open the map of the repository, or a copy of it that the user has asked for."""
    page = REPOSITORY_MAP
    if copy_to is not None:
        try:
            copy_to.write_bytes(page.read_bytes())
        except OSError as error:
            parser.error(f"cannot write {copy_to}: {error.strerror}")
        page = copy_to
    _show_page(page)
    if copy_to is None:
        print(
            "If the browser does not show it, save it where the browser may read: mgalt-stops map repository_map.html"
        )


def _show_page(file):
    """Open a page, or say where it is."""
    print(f"{'Opened' if open_page(file) else 'Open this file in a browser:'} {file.resolve()}")


def _check_folder(folder):
    """Make the folder, and fail if no file can be written there."""
    if folder is not None:
        folder.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=folder):
            pass


def run_mission(
    name: str | Mission,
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
    """Run a mission, or one that comes with the package by its name, print the report and show or save the plots.

    ``parallel``, ``workers`` and ``goal`` replace the settings of the mission. ``live_page`` is a file for
    ``LivePage``.
    """
    mission = copy.deepcopy(name) if isinstance(name, Mission) else get_mission(name)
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
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("list", help="list the missions")
    new = commands.add_parser("new", help="write a file with a mission of your own to change")
    new.add_argument("file", type=Path, help="such as my_mission.py")
    commands.add_parser(
        "planet-data",
        help="download the planet positions for missions before 1970 or after 2030. A run does this by itself when it "
        "needs them, so this is for computers that will have no internet then",
    )
    show_map = commands.add_parser(
        "map", help="show a map of the code in the browser, with the equations. Runs nothing"
    )
    show_map.add_argument("file", type=Path, nargs="?", help="save the map to this file, and show that one")
    run = commands.add_parser("run", help="run a mission")
    run.add_argument("mission", help="name from the list, or a file of your own, such as my_mission.py")
    run.add_argument("--seed", type=partial(_whole_number, 0), help="number that makes the run repeatable")
    mode = run.add_mutually_exclusive_group()
    mode.add_argument("--parallel", action="store_true", default=None, help="use several cores")
    mode.add_argument("--serial", dest="parallel", action="store_false", help="use one core")
    run.add_argument("--workers", type=partial(_whole_number, 1), help="number of threads (default: one per core)")
    run.add_argument(
        "--goal", choices=("cost", "propellant"), help="'propellant': closed trajectories first, then least propellant"
    )
    run.add_argument("--no-plots", dest="plots", action="store_false", help="do not show the plots")
    run.add_argument("--save-plots", type=Path, metavar="FOLDER", help="save the plots instead of showing them")
    run.add_argument(
        "--view",
        type=Path,
        metavar="FILE",
        help="save the flight as a page to explore, such as flight.html, and open that in place of the plots",
    )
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
    run.add_argument("--json", type=Path, metavar="FILE", help="also save the result as numbers for other programs")
    run.add_argument("--quiet", action="store_true", help="only print the result and warnings")
    return parser


def _whole_number(least, text):
    try:
        number = int(text)
    except ValueError:
        number = least - 1
    if number < least:
        raise argparse.ArgumentTypeError(f"must be a whole number of at least {least}, not {text}")
    return number
