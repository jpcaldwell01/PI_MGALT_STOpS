"""The look of all figures, and the parts that several of them share.

``styled`` applies the style while a figure is made, and leaves Matplotlib's own settings as the user has them.
"""

import functools

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import dates as mdates
from matplotlib import patheffects
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

from mgalt_stops.colors import GRID, INK, PAPER, SERIES, SOFT

UNIX_EPOCH = 2440587.5  # Julian date at which Matplotlib's dates begin
HALO = [patheffects.withStroke(linewidth=2.5, foreground=PAPER)]
STYLE = {
    "font.family": "sans-serif",
    "font.size": 9,
    "text.color": INK,
    "axes.titlesize": 10,
    "axes.titlelocation": "left",
    "axes.titleweight": "bold",
    "axes.labelcolor": SOFT,
    "axes.edgecolor": SOFT,
    "axes.linewidth": 0.8,
    "axes.grid": True,
    "axes.axisbelow": True,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.prop_cycle": plt.cycler(color=SERIES),
    "axes.formatter.use_mathtext": True,
    "grid.color": GRID,
    "grid.linewidth": 0.8,
    "xtick.color": SOFT,
    "ytick.color": SOFT,
    "legend.frameon": False,
    "legend.fontsize": 8.5,
    "figure.facecolor": PAPER,
    "axes.facecolor": PAPER,
    "savefig.facecolor": PAPER,
    "svg.fonttype": "none",  # text stays text
    "pdf.fonttype": 42,
}


def styled(plot):
    """Let a function that makes a figure, or saves several, do so in the style of this module."""

    @functools.wraps(plot)
    def make(*arguments, **options):
        with plt.style.context(["default", STYLE]):
            figure = plot(*arguments, **options)
            # Matplotlib makes more ticks later, when the style is not there any more
            for axes in getattr(figure, "axes", ()):
                axes.tick_params(colors=SOFT, labelsize=8.5, grid_color=GRID, grid_linewidth=0.8)
            return figure

    return make


def headline(figure, result, text):
    """The planets of the mission and what the figure shows, above everything else."""
    route = " \N{RIGHTWARDS ARROW} ".join(result.problem.mission.bodies)
    figure.suptitle(f"{route}: {text}", x=0.01, ha="left", fontsize=11, weight="bold")


def to_days(julian_dates):
    """Julian dates as the numbers that Matplotlib's date axes use."""
    return np.asarray(julian_dates, dtype=float) - UNIX_EPOCH


def date_axis(axes):
    """Dates with as little text as possible."""
    locator = mdates.AutoDateLocator(minticks=4, maxticks=9)
    axes.xaxis.set_major_locator(locator)
    axes.xaxis.set_major_formatter(mdates.ConciseDateFormatter(locator, show_offset=False))


def log_axis(axis, ticks=9):
    """Powers of ten with room between them, also over twenty of them."""
    axis.set_major_locator(LogLocator(numticks=ticks))
    axis.set_minor_formatter(NullFormatter())


def percent_axis(axis):
    """Write shares as percent."""
    axis.set_major_formatter(FuncFormatter(lambda value, _: f"{100 * value:g} %"))


def badge(axes, x, y, text, transform=None, size=8):
    """A number in a circle, which stands for a planet in all figures."""
    return axes.text(
        x,
        y,
        str(text),
        transform=transform or axes.transData,
        ha="center",
        va="center",
        fontsize=size,
        fontweight="bold",
        color=INK,
        bbox={"boxstyle": "circle,pad=0.22", "facecolor": PAPER, "edgecolor": INK, "linewidth": 1},
        zorder=6,
        clip_on=False,
    )


def threshold(axes, value, text, side="left"):
    """A dashed line across the axes with its meaning."""
    axes.axhline(value, color=SOFT, linewidth=1.2, dashes=(5, 3), zorder=1.5)
    axes.annotate(
        text,
        (0 if side == "left" else 1, value),
        xycoords=("axes fraction", "data"),
        xytext=(4 if side == "left" else -4, -3),
        textcoords="offset points",
        ha=side,
        va="top",
        fontsize=8,
        color=SOFT,
        path_effects=HALO,
        zorder=5,
    )


class Placer:
    """Finds places for labels next to points so that they do not cover each other. All sizes in points."""

    def __init__(self, scale, size=None):
        self.scale = scale  # points for one unit of the axes
        self.size = size  # of the axes, from the origin. Labels stay inside
        self.boxes = []

    def place(self, x, y, width, height, distance, direction):
        """Offset of the middle of a label from (x, y), as close as possible to ``direction`` [rad]."""
        for reach in (1, 1.6, 2.3, 3.1, 4):
            for turn in (0, 0.6, -0.6, 1.2, -1.2, 1.9, -1.9, 2.6, -2.6):
                angle = direction + turn
                offset = (
                    (distance * reach + width / 2) * np.cos(angle),
                    (distance * reach + height / 2) * np.sin(angle),
                )
                box = (x * self.scale + offset[0], y * self.scale + offset[1], width, height)
                if self._inside(box) and not any(_overlap(box, other) for other in self.boxes):
                    self.boxes.append(box)
                    return offset
        return offset

    def _inside(self, box):
        """Whether a box is inside the axes."""
        return self.size is None or all(box[i + 2] / 2 <= box[i] <= self.size[i] - box[i + 2] / 2 for i in range(2))


def _overlap(one, other):
    """Whether two boxes cover each other. They are (x, y, width, height), with x and y in their middle."""
    return abs(one[0] - other[0]) < (one[2] + other[2]) / 2 and abs(one[1] - other[1]) < (one[3] + other[3]) / 2
