"""What the engine and the spacecraft do from the departure to the arrival."""

import matplotlib.pyplot as plt
import numpy as np

from mgalt_stops.colors import INK, SOFT, leg_color
from mgalt_stops.ephemeris.dates import from_jd
from mgalt_stops.flight import describe_flight
from mgalt_stops.plotting.style import badge, date_axis, headline, styled, to_days

CHARACTER = 5.4  # width [points]


@styled
def plot_time_history(result, new_figure=plt.figure):
    """Thrust, its angle, mass, distance from the Sun and speed against the date."""
    flight = describe_flight(result.problem, result.best)
    figure = new_figure(figsize=(10, 9.5), layout="constrained")
    rows = figure.add_gridspec(6, 1, height_ratios=[0.5, 1, 1.2, 1, 1, 1])
    top = figure.add_subplot(rows[0])
    panels = [figure.add_subplot(rows[i], sharex=top) for i in range(1, 6)]
    draw_planets(top, flight, 9 * 72)
    for panel, draw in zip(panels, (draw_thrust, draw_angle, draw_mass, draw_radius, draw_speed), strict=True):
        draw(panel, flight)
        mark_planets(panel, flight)
        if panel is not panels[-1]:
            panel.tick_params(labelbottom=False)
    date_axis(panels[-1])
    panels[-1].set_xlabel("Date")
    figure.align_ylabels(panels)
    headline(figure, result, "the flight in time")
    return figure


def duty_cycle(tracks):
    """Share of the time that the engine is on."""
    on = total = 0
    for track in tracks:
        days = np.diff(track.dates)
        total += np.sum(days)
        on += np.sum(days[(track.thrust[1:] > 0) & (track.thrust[:-1] > 0)])
    return on / total if total else 0.0


def mark_planets(axes, flight):
    """A vertical line at the date of every planet."""
    for date in to_days(flight.dates):
        axes.axvline(date, color=SOFT, linewidth=0.8, zorder=1)


def draw_planets(axes, flight, width, names=True):
    """The names and dates of the planets above their lines, in as many rows as they need. ``width`` in points.

    Without ``names``, only the numbers."""
    dates = to_days(flight.dates)
    first, last = dates[0], dates[-1]
    margin = 0.02 * (last - first)
    scale = width / (last - first + 2 * margin)
    axes.set_xlim(first - margin, last + margin)
    texts = [f"{encounter.body}, {from_jd(encounter.date):%d %b %Y}" for encounter in flight.encounters]
    x = (dates - first) * scale
    rows, left = _rows(x, [CHARACTER * len(text) + 14 if names else 8 for text in texts])
    for encounter, date, text, row, leftwards in zip(flight.encounters, dates, texts, rows, left, strict=True):
        axes.plot([date, date], [-0.7, row], color=SOFT, linewidth=0.8, clip_on=False, zorder=1)
        badge(axes, date, row, encounter.number)
        axes.annotate(
            text if names else "",
            (date, row),
            xytext=(-11 if leftwards else 11, 0),
            textcoords="offset points",
            ha="right" if leftwards else "left",
            va="center",
            fontsize=8.5,
        )
    axes.set_ylim(-0.7, max(max(rows) + 0.6, 1))
    axes.axis("off")


def _rows(x, lengths):
    """A row for each label, from the bottom, and whether it stands on the left of its line.

    No label covers another one, and no line that comes down from a label goes through one further down.
    """
    count, rows = len(x), {}
    left = [i == count - 1 or x[i] + lengths[i] > x[-1] - 10 for i in range(count)]
    order = [i for i in reversed(range(count)) if not left[i]] + [i for i in range(count) if left[i]]
    for i in order:
        start, end = (x[i] - lengths[i], x[i] + 8) if left[i] else (x[i] - 8, x[i] + lengths[i])
        below = [
            row
            for j, row in rows.items()
            if x[j] - (lengths[j] if left[j] else 8) < end and x[j] + (8 if left[j] else lengths[j]) > start
        ]
        rows[i] = max(below, default=-1) + 1
    return [rows[i] for i in range(count)], left


def _draw(axes, flight, quantity):
    """One line for each arc. ``quantity`` takes it from a ``Track``."""
    for i, leg in enumerate(flight.tracks):
        for track in leg:
            axes.plot(to_days(track.dates), quantity(track), color=leg_color(i), linewidth=2, gid=f"leg {i + 1}")


def draw_thrust(axes, flight, unit="Thrust (N)"):
    """Thrust [N], filled below. Dashed, if the engine is not always at its limit: the most that it can give."""
    tracks = [track for leg in flight.tracks for track in leg]
    share, limited = duty_cycle(tracks), any(np.any(track.thrust != track.available) for track in tracks)
    solar = any(np.ptp(track.available) > 0 for track in tracks)
    for i, leg in enumerate(flight.tracks):
        for track in leg:
            days = to_days(track.dates)
            axes.fill_between(days, track.thrust, color=leg_color(i), alpha=0.25, linewidth=0)
            axes.plot(days, track.thrust, color=leg_color(i), linewidth=1.6, gid=f"leg {i + 1}")
            if limited or solar:
                axes.plot(days, track.available, color=INK, linewidth=0.9, dashes=(4, 2), zorder=2.5)
    text = f"Thrust, engine on for {100 * share:.0f} % of the time"
    on = [track.thrust[track.thrust > 0] / track.available[track.thrust > 0] for track in tracks]
    if any(np.any(throttle < 0.999) for throttle in on):  # less than that cannot be seen
        text += ", not always at full thrust"
    if limited or solar:
        text += "; dashed: the most that " + ("the solar power allows" if solar else "the engine can give")
    axes.set_title(text, fontweight="normal")
    axes.set(ylabel=unit, ylim=(0, 1.12 * max(np.max(track.available) for track in tracks)))


def draw_angle(axes, flight):
    """Nothing is drawn where the engine is off."""
    for i, leg in enumerate(flight.tracks):
        for track in leg:
            days, angle = to_days(track.dates), track.angle.copy()
            # A new segment, or a turn past 180 deg, starts a new line
            breaks = np.flatnonzero((np.diff(track.segment) != 0) | (np.abs(np.diff(angle)) > 180)) + 1
            axes.plot(
                np.insert(days, breaks, np.nan),
                np.insert(angle, breaks, np.nan),
                color=leg_color(i),
                linewidth=2.2,
                solid_capstyle="butt",
                gid=f"leg {i + 1}",
            )
    axes.axhline(0, color=SOFT, linewidth=0.8, zorder=1)
    axes.set_title(
        "Thrust angle from the local horizontal: 0 forward, 90 away from the Sun, 180 backward", fontweight="normal"
    )
    axes.set(ylabel="Angle (deg)", ylim=(-185, 185), yticks=range(-180, 181, 90))


def draw_mass(axes, flight):
    """Mass of the spacecraft [kg]."""
    _draw(axes, flight, lambda track: track.mass)
    start, end = flight.tracks[0][0].mass[0], flight.tracks[-1][-1].mass[-1]
    axes.set_title(
        f"Mass, from {start:,.0f} to {end:,.0f} kg: {100 * (1 - end / start):.1f} % burned", fontweight="normal"
    )
    axes.set(ylabel="Mass (kg)", ylim=(0, 1.08 * start))
    axes.yaxis.set_major_formatter("{x:,.0f}")


def draw_radius(axes, flight):
    """Distance from the Sun [AU]."""
    _draw(axes, flight, lambda track: track.radius)
    axes.set_title("Distance from the Sun", fontweight="normal")
    axes.set_ylabel("Distance (AU)")


def draw_speed(axes, flight):
    """Speed around the Sun [km/s]."""
    _draw(axes, flight, lambda track: track.speed)
    axes.set_title("Speed around the Sun. Flybys change it at once", fontweight="normal")
    if len(flight.tracks) == 1:
        axes.set_title("Speed around the Sun", fontweight="normal")
    axes.set_ylabel("Speed (km/s)")
