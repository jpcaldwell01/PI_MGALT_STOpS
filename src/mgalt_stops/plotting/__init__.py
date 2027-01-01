"""Figures of a finished run.

Every ``plot_`` function takes the result of ``optimize`` and returns a Matplotlib figure. Change it as you like, and
show it with ``matplotlib.pyplot.show`` or save it with its ``savefig``. ``save_plots`` saves all of them.
"""

from functools import partial
from pathlib import Path

from matplotlib.figure import Figure

from mgalt_stops.plotting.convergence import plot_convergence
from mgalt_stops.plotting.flybys import plot_flybys
from mgalt_stops.plotting.history import plot_time_history
from mgalt_stops.plotting.leg_costs import plot_leg_costs
from mgalt_stops.plotting.propellant import closed_trajectories, plot_propellant
from mgalt_stops.plotting.style import styled
from mgalt_stops.plotting.summary import plot_summary
from mgalt_stops.plotting.trajectory import plot_trajectory
from mgalt_stops.plotting.windows import window_maker

__all__ = [
    "figures_of",
    "plot_convergence",
    "plot_flybys",
    "plot_leg_costs",
    "plot_propellant",
    "plot_result",
    "plot_summary",
    "plot_time_history",
    "plot_trajectory",
    "save_plots",
]

DPI = 150  # of PNG files, and of clouds of points in the others


def figures_of(result) -> dict:
    """The functions that have something to draw for this run, by the names of their files."""
    mission, flown = result.problem.mission, bool(result.best.legs)
    everything = {
        "summary": (plot_summary, flown),
        "trajectory": (plot_trajectory, flown),
        "time_history": (plot_time_history, flown),
        "flybys": (plot_flybys, flown and mission.legs > 1),
        "convergence": (plot_convergence, bool(result.islands)),
        "leg_costs": (plot_leg_costs, bool(result.islands) and mission.legs > 1),
        "propellant": (plot_propellant, flown and closed_trajectories(result).size > 0),
    }
    return {name: plot for name, (plot, useful) in everything.items() if useful}


def plot_result(result) -> dict:
    """All figures of a run by name, ready for ``matplotlib.pyplot.show``, in windows that fit on the screen."""
    new_window = window_maker()
    return {name: plot(result, partial(new_window, name)) for name, plot in figures_of(result).items()}


@styled
def save_plots(result, folder: Path, file_format: str = "png") -> list[Path]:
    """Save all figures of a run in a folder. Works without a display, and opens no windows."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    files = []
    for name, plot in figures_of(result).items():
        files.append(folder / f"{name}.{file_format}")
        plot(result, Figure).savefig(files[-1], dpi=DPI)
    return files
