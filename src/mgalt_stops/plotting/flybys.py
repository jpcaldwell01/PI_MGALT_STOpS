"""The geometry of every flyby."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle

from mgalt_stops.colors import FAINT, INK, SOFT, leg_color, short_number
from mgalt_stops.ephemeris.constants import BODIES
from mgalt_stops.ephemeris.dates import from_jd
from mgalt_stops.flight import describe_flight
from mgalt_stops.plotting.style import headline, styled

COLUMNS = 4
SIZE = 3.2  # half the width of a panel, in distances of the periapsis


@styled
def plot_flybys(result, new_figure=plt.figure):
    """The path around each planet as the planet sees it, and the numbers that describe it."""
    flybys = describe_flight(result.problem, result.best).flybys
    columns = min(COLUMNS, len(flybys))
    rows = -(-len(flybys) // columns)
    figure = new_figure(figsize=(max(3.1 * columns, 4), 4.5 * rows + 0.8), layout="constrained")
    figure.get_layout_engine().set(w_pad=0.12)
    grid = figure.add_gridspec(2 * rows, columns, height_ratios=[3, 1.25] * rows)
    for i, flyby in enumerate(flybys):
        row, column = 2 * (i // columns), i % columns
        draw_flyby(figure.add_subplot(grid[row, column]), flyby)
        write_numbers(figure.add_subplot(grid[row + 1, column]), flyby)
    headline(figure, result, "flybys")
    text = (
        "Seen from the north, moving with the planet, which is to scale.\n"
        "The Sun is on the left, and the planet moves up."
    )
    figure.supxlabel(text, x=0.01, ha="left", fontsize=8.5, color=SOFT)
    return figure


def hyperbola(flyby, size):
    """The path in distances of the periapsis, with the planet at the origin (points, 2)."""
    turn = flyby.incoming - flyby.outgoing
    if not np.linalg.norm(turn):  # no gravity, or no speed
        across = np.array([flyby.incoming[1], -flyby.incoming[0]])
        return across + np.linspace(-size, size, 2)[:, None] * flyby.incoming
    nearest = turn / np.linalg.norm(turn)  # direction of the periapsis
    along = flyby.incoming + flyby.outgoing
    along = along / np.linalg.norm(along)
    e = flyby.eccentricity
    furthest = np.arccos(np.clip(((1 + e) / size - 1) / e, -1, 1))  # where the distance is ``size``
    anomaly = np.linspace(-furthest, furthest, 200)
    distance = (1 + e) / (1 + e * np.cos(anomaly))
    return distance[:, None] * (np.cos(anomaly)[:, None] * nearest + np.sin(anomaly)[:, None] * along)


def draw_flyby(axes, flyby):
    """The path around one planet, in the colors of the legs before and after it. Dashed: without the planet."""
    encounter, leg = flyby.encounter, flyby.encounter.number - 2
    path = hyperbola(flyby, SIZE * 1.5)
    half = len(path) // 2
    axes.axhline(0, color=FAINT, linewidth=0.8, zorder=1)
    axes.add_patch(Circle((0, 0), BODIES[encounter.body].radius / flyby.periapsis, color=SOFT, zorder=3))
    axes.plot(0, 0, "o", color=SOFT, markersize=3, zorder=3)
    axes.plot(*path[: half + 1].T, color=leg_color(leg), linewidth=2.2, zorder=2)
    axes.plot(*path[half:].T, color=leg_color(leg + 1), linewidth=2.2, zorder=2)
    beyond = path[half] + np.array([0, 2 * SIZE])[:, None] * flyby.incoming
    axes.plot(*beyond.T, color=SOFT, linewidth=1, dashes=(2, 2), zorder=1.5)
    for point, direction in ((path[half // 2], flyby.incoming), (path[-half // 2], flyby.outgoing)):
        inside = np.max(np.abs(point)) < SIZE
        place = point if inside else direction * SIZE * 0.7
        axes.annotate(
            "", place + 0.28 * direction, place - 0.05 * direction, arrowprops={"arrowstyle": "-|>", "color": INK}
        )
    axes.set(xlim=(-SIZE, SIZE), ylim=(-SIZE, SIZE), xticks=[], yticks=[])
    axes.set_aspect("equal")
    axes.spines[:].set_visible(True)
    axes.spines[:].set_color(FAINT)
    axes.set_title(f"{encounter.number}  {encounter.body}, {from_jd(encounter.date):%d %b %Y}")


def write_numbers(axes, flyby):
    """The table below the path."""
    axes.axis("off")
    change = flyby.speed_after - flyby.speed_before
    rows = [
        ("Periapsis height", f"{flyby.height:,.0f} km"),
        ("Lowest allowed", f"{flyby.lowest:,.0f} km"),
        ("Turn of the velocity", f"{short_number(flyby.turn)} deg"),
        ("v infinity", f"{flyby.v_infinity:.2f} km/s"),
        ("Speed around the Sun", f"{flyby.speed_before:.2f} km/s"),
        ("  after the flyby", f"{flyby.speed_after:.2f} km/s ({change:+.2f})"),
    ]
    names, values = ("\n".join(column) for column in zip(*rows, strict=True))
    axes.text(0, 1, names, transform=axes.transAxes, va="top", color=SOFT, fontsize=8.5, linespacing=1.45)
    axes.text(1, 1, values, transform=axes.transAxes, va="top", ha="right", fontsize=8.5, linespacing=1.45)
