"""The trajectory around the Sun, and the list of its planets and legs beside it."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from mgalt_stops.colors import ALARM, FAINT, INK, PAPER, SOFT, SUN, leg_color, short_number
from mgalt_stops.ephemeris.dates import from_jd
from mgalt_stops.flight import describe_flight
from mgalt_stops.plotting.style import HALO, Placer, badge, headline, styled

ARROW = 0.3  # length for the largest thrust [inches]
MOST_ARROWS = 24  # for each arc
SPACING = 30  # between the arrows of a thrust that turns steadily [points]
FAR_APART = 2.2  # ratio of two planet orbits, from which on the inner ones get their own view
MARGIN = 1.12  # around the orbits
PANEL = 5.2  # width of a view [inches]


@styled
def plot_trajectory(result, new_figure=plt.figure):
    """Orbits and trajectory seen from the north, a closer view if they are small, and the planets with dates."""
    flight = describe_flight(result.problem, result.best)
    views = views_of(flight)
    figure = new_figure(figsize=(PANEL * len(views) + 3.1, PANEL + 0.9), layout="constrained")
    grid = figure.add_gridspec(1, len(views) + 1, width_ratios=[PANEL] * len(views) + [2.9])
    for i, axes in enumerate(figure.add_subplot(grid[i]) for i in range(len(views))):
        draw_view(axes, flight, views, i, PANEL * 72 * 0.88)
    draw_itinerary(figure.add_subplot(grid[-1]), result, flight)
    figure.legend(handles=key(flight), loc="outside lower left", ncols=6)
    headline(figure, result, "trajectory")
    return figure


def views_of(flight):
    """Half the width of each view [AU]. The second one is for planets much closer to the Sun than the others."""
    sizes = sorted(np.max(np.hypot(*e.orbit.T)) for e in flight.encounters)
    flown = max(np.max(track.radius) for leg in flight.tracks for track in leg)
    views = [MARGIN * max(sizes[-1], flown)]
    jumps = [outer / inner for inner, outer in zip(sizes, sizes[1:], strict=False)]
    if jumps and max(jumps) > FAR_APART:
        views.append(1.3 * sizes[int(np.argmax(jumps))])
    return views


def draw_view(axes, flight, views, view, width):
    """One view. ``width`` is that of the axes [points], to keep labels apart."""
    size, closer = views[view], views[view + 1] if view + 1 < len(views) else 0
    axes.set(xlim=(-size, size), ylim=(-size, size), xlabel="x (AU)", ylabel="y (AU)")
    axes.set_title("Closer view of the inner orbits" if view else "Seen from the north of the ecliptic")
    axes.set_aspect("equal", adjustable="box")
    axes.plot(0, 0, "o", color=SUN, markeredgecolor=SOFT, markeredgewidth=0.5, markersize=9, zorder=3)
    if closer:
        box = Rectangle((-closer, -closer), 2 * closer, 2 * closer, fill=False, edgecolor=SOFT, linewidth=0.8)
        axes.add_patch(box)
    orbits = {encounter.body: encounter.orbit for encounter in flight.encounters}
    for orbit in orbits.values():
        axes.plot(*orbit.T, color=FAINT, linewidth=0.9, zorder=1)
    strongest = max(np.max(track.thrust) for leg in flight.tracks for track in leg)
    for i, leg in enumerate(flight.tracks):
        for track in leg:
            _draw_track(axes, track, i, strongest, width / (2 * size), closer)
    _draw_matches(axes, flight)
    _draw_labels(axes, flight, orbits, size, closer, width)


def _draw_track(axes, track, leg, strongest, scale, closer):
    """``scale`` is in points for each AU."""
    (x, y), color, name = track.positions.T, leg_color(leg), f"leg {leg + 1}"
    on = track.thrust > 0
    revolutions = track.revolutions
    thick = 2.4 if revolutions < 4 else 1.2
    axes.plot(
        np.where(on, x, np.nan),
        y,
        color=color,
        linewidth=thick,
        solid_capstyle="round",
        zorder=2.5,
        gid=f"{name} thrust",
    )
    axes.plot(np.where(on, np.nan, x), y, color=color, linewidth=1.3, dashes=(3, 2), zorder=2.5, gid=f"{name} coast")
    segments = np.unique(track.segment)
    if len(segments) > 1:
        places = np.array([np.mean(np.flatnonzero(track.segment == segment)).astype(int) for segment in segments])
    else:
        way = np.concatenate(([0], np.cumsum(np.hypot(np.diff(x), np.diff(y))))) * scale
        arrows = min(MOST_ARROWS, max(1, round(way[-1] / SPACING)))
        places = np.searchsorted(way, (np.arange(arrows) + 0.5) / arrows * way[-1])
    places = places[on[places] & (np.max(np.abs(track.positions[places]), axis=1) > closer)]
    if len(places):
        arrow = track.direction[places] * (track.thrust[places] / strongest)[:, None]
        axes.quiver(
            x[places],
            y[places],
            *arrow.T,
            color=INK,
            units="inches",
            width=0.011,
            headwidth=4.5,
            headlength=5,
            headaxislength=4.5,
            scale=1 / ARROW,
            scale_units="inches",
            gid=f"{name} direction",
            zorder=3.5,
        )


def _draw_matches(axes, flight):
    for leg, gap in zip(flight.tracks, flight.gaps, strict=True):
        if flight.closed:
            if len(leg) == 2:
                axes.plot(*gap.ends[0], "D", color=PAPER, markeredgecolor=INK, markersize=4.5, zorder=4)
        else:
            axes.plot(*gap.ends.T, color=ALARM, linewidth=1.6, dashes=(1.5, 1), zorder=4, gid="gap")
            axes.plot(*gap.ends.T, "D", color=PAPER, markeredgecolor=ALARM, markersize=5, linestyle="none", zorder=4.1)


def _draw_labels(axes, flight, orbits, size, closer, width):
    placer = Placer(width / (2 * size))
    placer.boxes.append((0, 0, 14, 14))  # the Sun
    for encounter in flight.encounters:
        if np.max(np.abs(encounter.position)) <= size:
            axes.plot(*encounter.position, "o", color=INK, markersize=5.5, zorder=4.5)
            placer.boxes.append((*(encounter.position * placer.scale), 7, 7))
    for encounter in flight.encounters:
        x, y = encounter.position
        if max(abs(x), abs(y)) > size or max(abs(x), abs(y)) < closer:
            continue
        offset = placer.place(x, y, 15, 15, 5, np.arctan2(y, x))
        badge(axes, *(encounter.position + np.array(offset) / placer.scale), encounter.number)
    _name_orbits(axes, flight, orbits, size, closer, placer)


def _name_orbits(axes, flight, orbits, size, closer, placer):
    """The name of each planet beside its orbit, where most room is."""
    lines = [track.positions[::4] for leg in flight.tracks for track in leg] + [orbit[::6] for orbit in orbits.values()]
    taken = np.vstack(lines) * placer.scale
    for body, orbit in orbits.items():
        half = np.array([3.0 * len(body) + 2, 7])
        points = orbit[::12] * placer.scale
        outwards = points / np.linalg.norm(points, axis=1, keepdims=True)
        beside = outwards * (4 + np.abs(outwards @ np.diag(half)).sum(axis=1, keepdims=True))
        places = np.vstack((points + beside, points - beside))
        if np.max(np.abs(orbit)) < closer:
            continue
        inside = np.all(np.abs(places) + half < size * placer.scale, axis=1)
        inside &= np.max(np.abs(places), axis=1) > closer * placer.scale
        if not inside.any():
            continue
        places = places[inside]
        boxes = np.array([box[:2] for box in placer.boxes])
        gaps = np.abs(places[:, None] - np.vstack((taken, boxes))) / half
        x, y = places[np.argmax(np.min(np.max(gaps, axis=2), axis=1))]
        placer.boxes.append((x, y, *(2 * half)))
        axes.text(
            x / placer.scale,
            y / placer.scale,
            body,
            ha="center",
            va="center",
            fontsize=8.5,
            color=SOFT,
            path_effects=HALO,
            zorder=3,
        )


def key(flight):
    """What the marks mean."""
    tracks = [track for leg in flight.tracks for track in leg]
    marks = [
        Line2D([], [], color=SOFT, linewidth=2.4, label="Engine on"),
        Line2D(
            [], [], color=INK, marker=r"$\rightarrow$", markersize=11, linestyle="none", label="Direction of thrust"
        ),
    ]
    if any(np.any(track.thrust == 0) for track in tracks):
        marks.insert(1, Line2D([], [], color=SOFT, linewidth=1.3, dashes=(3, 2), label="Engine off"))
    if not flight.closed:
        style = {"color": ALARM, "marker": "D", "markerfacecolor": PAPER, "markersize": 5}
        marks.append(Line2D([], [], linewidth=1.6, linestyle=(0, (1.5, 1)), label="Gap between the arcs", **style))
    elif any(len(leg) == 2 for leg in flight.tracks):
        style = {"color": PAPER, "markeredgecolor": INK, "markersize": 4.5, "linestyle": "none"}
        marks.append(Line2D([], [], marker="D", label="Match point, where the arcs meet", **style))
    marks.append(Line2D([], [], color=INK, marker="o", markersize=5.5, linestyle="none", label="Planet at that date"))
    return marks


def state_of(result, flight):
    """Whether the trajectory is closed, in words."""
    if flight.closed:
        return f"CLOSED within the tolerances, cost {short_number(result.best.cost)}"
    return f"NOT CLOSED, cost {short_number(result.best.cost)}"


def draw_itinerary(axes, result, flight):
    """The planets with their dates, and between them the legs in their colors."""
    evaluation, count = result.best, len(flight.encounters)
    axes.set(xlim=(0, 1), ylim=(2 * count - 0.6, -1.9))
    axes.axis("off")
    axes.text(0, -1.5, state_of(result, flight), color=INK if flight.closed else ALARM, weight="bold", fontsize=8.5)
    for i, encounter in enumerate(flight.encounters):
        row = 2 * i
        badge(axes, 0.06, row, encounter.number)
        flyby = next((flyby for flyby in flight.flybys if flyby.encounter is encounter), None)
        middle = row - 0.22 if flyby else row
        axes.text(0.16, middle, encounter.body, va="center", weight="bold")
        axes.text(1, middle, f"{encounter.kind} {from_jd(encounter.date):%d %b %Y}", va="center", ha="right")
        if flyby:
            turn = f"turn {short_number(flyby.turn)} deg"
            text = f"{flyby.height:,.0f} km, v\N{INFINITY} {flyby.v_infinity:.2f} km/s, {turn}"
            axes.text(0.16, row + 0.27, text, va="center", color=SOFT, fontsize=7.8)
        if i == count - 1:
            break
        axes.plot([0.06, 0.06], [row + 0.42, row + 1.58], color=leg_color(i), linewidth=4, solid_capstyle="butt")
        days = flight.encounters[i + 1].date - encounter.date
        burned = evaluation.forward_start[i, 4] - evaluation.backward_start[i, 4]
        lines = [f"{days:,.0f} days, burns {burned:,.0f} kg"]
        gap = flight.gaps[i]
        if not flight.closed:
            lines.append(f"gap {short_number(gap.distance)} AU, {short_number(gap.speed)} km/s")
        axes.text(0.16, row + 1, "\n".join(lines), va="center", color=SOFT, fontsize=8.5)
