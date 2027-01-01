"""A web page with the state of the run, written to a file again every few seconds.

One file without anything from outside: text, tables and drawings in SVG. It needs no server, no window and no plotting
library, and works the same with and without a display. The browser loads the file again by itself until the run ends.
"""

import html
import logging
import math
import os
import time
from contextlib import suppress
from datetime import datetime
from pathlib import Path

import numpy as np

from mgalt_stops.colors import ALARM, FAINT, GRID, INK, ISLANDS, PAPER, SOFT, SUN, leg_color
from mgalt_stops.config import Mission
from mgalt_stops.ephemeris.dates import from_jd
from mgalt_stops.flight import describe_flight
from mgalt_stops.monitoring.monitor import Monitor
from mgalt_stops.monitoring.tracker import clock_time, time_left_text
from mgalt_stops.progress import describe_score, short_score

log = logging.getLogger(__name__)

INTERVAL = 5.0  # [s]
MOST_TIME = 0.01  # share of the run time that the page may take. It is written less often, if it needs more
LONGEST = 30.0  # between two pages [s], however slow they are
# On Windows nobody can replace a file while another program reads it. How often to try, and the time in between [s]
TRIES, PAUSE = 5, 0.02
LAST_TRIES, LAST_PAUSE = 25, 0.1  # for the last page, which has no second chance
LOWEST, HIGHEST = 1e-12, 1e12  # costs in the chart


class LivePage(Monitor):
    """Give it to ``optimize`` as ``on_progress``, and open the file in a browser.

    The constructor writes a first page, so a folder where that is not possible gives an error before the run.
    """

    def __init__(self, file: str | Path, mission: Mission | None = None, interval: float = INTERVAL):
        super().__init__()
        self.file, self.mission, self.interval = Path(file), mission, interval
        self.file.parent.mkdir(parents=True, exist_ok=True)
        self._next = -math.inf
        self._flight = None, ""  # the trajectory that was drawn last, and its drawing
        self._told = False
        self._ended = False
        self._replace(self._page("Starting"))

    def show(self):
        """Write the page again, if it is time."""
        if self.tracker.now >= self._next:
            self._write("Running")

    def finish(self, result):
        """Show the result of ``optimize``, which is a little better than what was known during the last step."""
        self._safely(self._finish, result)

    def _finish(self, result):
        self._ended = True
        self._write("Finished", result)

    def close(self, stopped):
        """Write the last page, unless ``finish`` has done so."""
        if not self._ended:
            self._write("Stopped" if stopped else "Finished")

    def _write(self, state, result=None):
        """Make the page and replace the file, and plan the next time."""
        start = time.perf_counter()
        text, last = self._page(state, result), state != "Running"
        try:
            self._replace(text, *((LAST_TRIES, LAST_PAUSE) if last else (TRIES, PAUSE)))
        except OSError as error:  # for example a network drive that is away for a moment: try again the next time
            if last:
                old = "The run is over, but the live page %s could not be written and still shows an old state: %s"
                log.warning(old, self.file, error)
            elif not self._told:
                log.warning("The live page could not be written, and the run goes on: %s", error)
            self._told = True
        cost = time.perf_counter() - start
        self._next = self.tracker.clock() + max(self.interval, min(cost / MOST_TIME, LONGEST))

    def _replace(self, text, tries=TRIES, pause=PAUSE):
        """Replace the file in one step, so that a browser never sees half a page."""
        new = self.file.with_name(self.file.name + ".new")
        try:
            new.write_text(text, encoding="utf-8")
            for attempt in range(tries):
                try:
                    os.replace(new, self.file)
                    return
                except PermissionError:
                    if attempt == tries - 1:
                        raise
                    time.sleep(pause)
        finally:
            with suppress(OSError):  # it is only still there if something went wrong
                new.unlink(missing_ok=True)

    def _page(self, state, result=None):
        """The whole page as HTML. ``state`` is 'Starting', 'Running', 'Finished' or 'Stopped'."""
        tracker = self.tracker
        mission = tracker.latest.problem.mission if tracker.latest and tracker.latest.problem else self.mission
        name = " → ".join(mission.bodies) if mission else "Search for a trajectory"
        running = state in ("Starting", "Running")
        parts = [f"<header><h1>{html.escape(name)}</h1><p class='state {state.lower()}'>{state}</p></header>"]
        if mission:
            parts.append(f"<p class='soft'>Solver {mission.solver}, goal {mission.goal}</p>")
        if tracker.latest:
            parts += [_numbers(tracker, state, result), self._trajectory(tracker, result)]
            parts += [_convergence(tracker), _rounds(tracker, running)]
        elif running:
            parts.append("<p>The solver is getting ready. The first run on a computer takes up to a minute.</p>")
        parts.append(f"<p class='soft' id='news'>Written on {datetime.now():%d %b %Y at %H:%M:%S}</p>")
        return PAGE.format(
            refresh=f'<meta http-equiv="refresh" content="{max(1, round(self.interval))}">' if running else "",
            title=html.escape(f"{state}: {name}"),
            style=STYLE,
            body="\n".join(parts),
            script=SCRIPT.format(written=round(time.time() * 1000)) if running else "",
        )

    def _trajectory(self, tracker, result):
        """The section with the best trajectory. It is only drawn again when there is a better one."""
        best = result.best if result else tracker.trajectory()
        if best is None or not best.legs:
            return ""
        if self._flight[0] is not best:
            self._flight = best, _flight_section(describe_flight(tracker.latest.problem, best, 150, 120))
        return self._flight[1]


# ---- Parts of the page -------------------------------------------------------------------------- #


def _numbers(tracker, state, result):
    """The progress bar and the tiles with numbers."""
    latest = tracker.latest
    score, closed, evaluations, seconds = tracker.score, tracker.closed, tracker.evaluations, tracker.elapsed
    if result:
        problem = result.problem
        score, closed = problem.scores([result.best])[0][0], problem.is_closed(result.best)
        evaluations, seconds = result.evaluations, result.seconds
    share = 1.0 if state == "Finished" else tracker.share
    what, number = describe_score(tracker.goal, score).split(" ", 1)
    turn = "second stage" if tracker.second_stage else f"round {latest.migration} of {latest.migrations}"
    tiles = [
        (f"Best {what}", number, "closed" if closed else "not closed"),
        ("Progress", f"{100 * share:.0f} %", turn),
        ("Run time", clock_time(seconds), ""),
        ("Evaluations", f"{evaluations:,}", ""),
    ]
    if state == "Running":
        step = f"{latest.phase} {latest.step} of {latest.steps}"
        island = "Second stage" if tracker.second_stage else latest.algorithm
        left, more = (time_left_text(tracker).split(" + ") + [""])[:2]
        tiles.insert(2, ("Time left", left or "not known yet", f"and then the {more}" if more else "an estimate"))
        tiles.insert(2, ("At work", island, step))
        tiles[-1] = (*tiles[-1][:2], f"{tracker.rate:,.0f} per second" if tracker.rate else "")
    if tracker.model_quality is not None:
        tiles.append(("Model quality", f"{tracker.model_quality:.2f}", "SURROGATE, 1 is perfect"))
    cells = "".join(f"<div><dt>{a}</dt><dd>{b}<small>{c}</small></dd></div>" for a, b, c in tiles)
    return f"<progress value='{share:.3f}' max='1'>{100 * share:.0f} %</progress><dl>{cells}</dl>"


def _rounds(tracker, running):
    """The lowest score of every island in every round."""
    names, goal = {}, tracker.goal
    for turn in tracker.turns:
        names.setdefault(turn.island, turn.algorithm)
    found = {(turn.migration, turn.island): turn for turn in tracker.turns}
    rounds = sorted({turn.migration for turn in tracker.turns})
    last = tracker.turns[-1]
    rows = []
    for island, name in names.items():
        cells = []
        for migration in rounds:
            turn = found.get((migration, island))
            text = f"{short_score(goal, turn.score)}<small>{_turn_time(turn.seconds)}</small>" if turn else ""
            cells.append(f"<td{' class=now' if turn is last and running else ''}>{text}</td>")
        mark = f"<i style='background:{ISLANDS.get(name, INK)}'></i>"
        label = "Second stage" if name not in ISLANDS else name
        rows.append(f"<tr><th>{mark}{html.escape(label)}</th>{''.join(cells)}</tr>")
    head = "".join(f"<th>Round {migration}</th>" for migration in rounds)
    title = "Least propellant or lowest cost" if goal == "propellant" else "Lowest cost"
    return (
        f"<section><h2>{title} of each island, and its time</h2><div class='wide'><table>"
        f"<tr><th></th>{head}</tr>{''.join(rows)}</table></div></section>"
    )


def _turn_time(seconds):
    """Duration of a turn of an island, with tenths if it is short."""
    return f"{seconds:.1f} s" if seconds < 9.95 else clock_time(seconds)


# ---- Convergence -------------------------------------------------------------------------------- #

WIDTH, HEIGHT = 940, 314
LEFT, RIGHT, TOP, BOTTOM = 62, 30, 36, 40  # around the axes


def _convergence(tracker):
    """One chart, or two with the goal 'propellant': one for open and one for closed trajectories."""
    if tracker.goal != "propellant":
        return _chart(tracker, "Lowest cost of each island in each round", "Cost", 0, math.inf)
    charts = _chart(tracker, "Lowest cost, while nothing is closed", "Cost", 1, math.inf)
    if tracker.score < 1:
        charts += _chart(tracker, "Propellant of the closed trajectories", "Propellant", 0, 1)
    return charts


def _chart(tracker, title, label, low, high):
    """Steps of every turn with the scores from ``low`` to ``high``. Costs have a logarithmic axis."""
    share = high == 1
    curves = []
    for turn in tracker.turns:
        points = [(x, max(y, LOWEST)) for x, y in turn.curve if low <= y < high and y < HIGHEST]
        if points:
            following = [x for x, y in turn.curve if y < low]  # it goes on in the other chart
            end = following[0] if following else turn.before + turn.evaluations
            curves.append((turn, [*points, (end, points[-1][1])]))
    scores = [y for _, points in curves for _, y in points]
    if not scores:
        return ""
    if share:
        ticks = _round_ticks(min(scores) - 0.005, max(scores) + 0.005)
        place, text = float, "{:.3g} %".format
    else:
        bottom = math.floor(math.log10(min(min(scores), 0.1)))
        top = math.ceil(math.log10(max(max(scores), 10)))
        step = math.ceil((top - bottom) / 8)
        ticks = [10.0**power for power in range(bottom, top + step, step)]
        place, text = math.log10, _power
    first, last = place(ticks[0]), place(ticks[-1])
    total = max(tracker.evaluations, 1)

    def at(x, y):
        across = LEFT + (WIDTH - LEFT - RIGHT) * x / total
        return across, HEIGHT - BOTTOM - (HEIGHT - TOP - BOTTOM) * (place(y) - first) / (last - first)

    parts = [_text(0, 12, label)]  # above the number of the highest tick
    for tick in ticks:
        y = at(0, tick)[1]
        parts.append(_line(LEFT, y, WIDTH - RIGHT, y, GRID))
        parts.append(_text(LEFT - 7, y + 4, text(100 * tick if share else tick), "end"))
    for tick in _round_ticks(0, total, 6):
        if tick <= total:
            parts.append(_text(at(tick, ticks[0])[0], HEIGHT - BOTTOM + 17, f"{tick:,.0f}", "middle"))
    for turn in tracker.turns:
        if turn.island == 0 or turn.algorithm not in ISLANDS:
            x = at(turn.before, ticks[0])[0]
            parts.append(_line(x, TOP, x, HEIGHT - BOTTOM, SOFT))
            name = f"round {turn.migration}" if turn.algorithm in ISLANDS else "second stage"
            if x < WIDTH - RIGHT - 70:
                parts.append(_text(x + 4, TOP - 6, name))
    if not share:
        y = at(0, 1)[1]
        parts.append(_line(LEFT, y, WIDTH - RIGHT, y, INK, "stroke-dasharray='6 4'"))
        parts.append(_text(WIDTH - RIGHT, y - 5, "closed below 1", "end"))
    for turn, points in curves:
        name = turn.algorithm if turn.algorithm in ISLANDS else "Second stage"
        path = _steps([at(*point) for point in points])
        words = f"{name}, round {turn.migration}: {describe_score(tracker.goal, turn.score)}"
        parts.append(
            f"<path d='{path}' stroke='{ISLANDS.get(name, INK)}' stroke-width='2.4'><title>{words}</title></path>"
        )
    middle = (LEFT + WIDTH - RIGHT) / 2
    parts.append(_text(middle, HEIGHT - 5, "Evaluations of all islands together", "middle"))
    drawing = f"<svg viewBox='0 0 {WIDTH} {HEIGHT}' role='img' aria-label='{title}'>{''.join(parts)}</svg>"
    names = dict(sorted({turn.island: turn.algorithm for turn, _ in curves}.items())).values()
    key = "".join(
        f"<span><i style='background:{ISLANDS.get(n, INK)}'></i>{n if n in ISLANDS else 'Second stage'}</span>"
        for n in names
    )
    return f"<section><h2>{title}</h2><p class='key'>{key}</p>{drawing}</section>"


def _power(value):
    """A tick of a logarithmic axis, like 0.1 or 1e-08."""
    return f"{value:g}" if 0.01 <= value <= 1000 else f"1e{round(math.log10(value))}"


def _steps(points):
    """SVG path that goes across and then down, without steps too small to see."""
    path, drawn = [f"M{points[0][0]:.1f} {points[0][1]:.1f}"], points[0]
    for i, (x, y) in enumerate(points[1:], 2):
        if i == len(points) or x - drawn[0] >= 0.5:
            path.append(f"H{x:.1f}V{y:.1f}")
            drawn = x, y
    return "".join(path)


def _round_ticks(low, high, count=5):
    """Round numbers from below ``low`` to above ``high``."""
    width = (high - low) / count
    power = 10.0 ** math.floor(math.log10(width))
    step = next(power * factor for factor in (1, 2, 5, 10) if power * factor >= width)
    return [step * i for i in range(math.floor(low / step), math.ceil(high / step) + 1)]


# ---- Trajectory --------------------------------------------------------------------------------- #

VIEW = 400  # size of a view [pixels]
BADGE = 9  # radius


def _flight_section(flight):
    """The trajectory in one or two views, with the dates of the planets."""
    views = [
        _view(flight, size, flight.views[i + 1] if i + 1 < len(flight.views) else 0)
        for i, size in enumerate(flight.views)
    ]
    state = "closed" if flight.closed else "not closed: the arcs do not meet"
    return (
        f"<section><h2>Best trajectory, {state}</h2><div class='flight'>{''.join(views)}{_stops(flight)}</div>"
        f"<p class='key'><span><b></b>engine on</span><span><b class='off'></b>engine off</span>"
        f"{'' if flight.closed else '<span><b class=gap></b>gap between the arcs</span>'}"
        "<span>seen from the north</span></p></section>"
    )


def _view(flight, size, closer):
    """The trajectory as far as ``size`` from the Sun [AU]. ``closer`` is the size of the view inside this one, or 0."""

    def at(points):
        return np.asarray(points) * (1, -1) * VIEW / 2 / size + VIEW / 2

    parts = []
    for tick in _round_ticks(0, size, 4)[1:]:
        if tick > 0.93 * size:
            break
        x = float(at((tick, 0))[0])
        parts += [_line(x, VIEW - 6, x, VIEW, SOFT), _text(x, VIEW - 10, f"{tick:g} AU", "middle")]
    for body, orbit in {e.body: e.orbit for e in flight.encounters}.items():
        parts.append(_path(at(orbit), FAINT, 1, "", html.escape(body)))
    if closer:
        corner, side = float(at((-closer, closer))[0]), closer / size * VIEW
        parts.append(
            f"<rect x='{corner:.1f}' y='{corner:.1f}' width='{side:.1f}' height='{side:.1f}' stroke='{SOFT}'/>"
        )
    parts.append(f"<circle cx='{VIEW / 2}' cy='{VIEW / 2}' r='5' fill='{SUN}' stroke='{SOFT}'/>")
    for leg, tracks in enumerate(flight.tracks):
        for track in tracks:
            points, on = at(track.positions), track.thrust > 0
            edges = [0, *(np.flatnonzero(on[1:] != on[:-1]) + 1), len(on)]
            for start, end in zip(edges, edges[1:], strict=False):
                width, dashes = (3, "") if on[start] else (1.6, "stroke-dasharray='5 4'")
                parts.append(_path(points[start : end + 1], leg_color(leg), width, dashes, f"leg {leg + 1}"))
    if not flight.closed:
        for gap in flight.gaps:
            parts.append(_path(at(gap.ends), ALARM, 2, "stroke-dasharray='2 3'", f"gap of {gap.distance:.3g} AU"))
    taken = []
    for encounter in flight.encounters:
        if np.max(np.abs(encounter.position)) > size:
            continue
        x, y = at(encounter.position)
        outward = encounter.position * (1, -1) / np.linalg.norm(encounter.position)
        parts.append(f"<circle cx='{x:.1f}' cy='{y:.1f}' r='4' fill='{INK}'/>")
        if closer and np.max(np.abs(encounter.position)) < closer:
            continue  # its number is in the closer view
        # The first place outside of the orbit where there is no other number
        places = [(x, y) + outward * distance for distance in (17, 36, 55, -17, -36)]
        places = [np.clip(place, BADGE + 1, VIEW - BADGE - 1) for place in places]
        free = [p for p in places if all(np.hypot(*(p - q)) > 2 * BADGE + 1 for q in taken)]
        taken.append(place := (free or places)[0])
        parts.append(_badge(*place, encounter.number))
    return f"<svg viewBox='0 0 {VIEW} {VIEW}' class='view' role='img' aria-label='Trajectory'>{''.join(parts)}</svg>"


def _stops(flight):
    """The planets with their dates, and the legs between them."""
    rows = []
    flybys = {flyby.encounter.number: flyby for flyby in flight.flybys}
    for i, encounter in enumerate(flight.encounters):
        words = f"{encounter.kind}, {from_jd(encounter.date):%d %b %Y}"
        if encounter.number in flybys:
            words += f"<br>{flybys[encounter.number].height:,.0f} km above the planet"
        rows.append(f"<li><em>{encounter.number}</em><b>{html.escape(encounter.body)}</b><span>{words}</span></li>")
        if i < len(flight.tracks):
            burned = flight.tracks[i][0].mass[0] - flight.tracks[i][-1].mass[-1]
            days = flight.dates[i + 1] - encounter.date
            rows.append(
                f"<li><i style='background:{leg_color(i)}'></i><span>{days:,.0f} days, {burned:,.0f} kg</span></li>"
            )
    return f"<ol>{''.join(rows)}</ol>"


# ---- SVG ---------------------------------------------------------------------------------------- #


def _line(x1, y1, x2, y2, color, more=""):
    return f"<path d='M{x1:.1f} {y1:.1f}L{x2:.1f} {y2:.1f}' stroke='{color}' {more}/>"


def _path(points, color, width, more="", title=""):
    places = "L".join(f"{x:.1f} {y:.1f}" for x, y in points)
    return f"<path d='M{places}' stroke='{color}' stroke-width='{width}' {more}><title>{title}</title></path>"


def _text(x, y, text, anchor="start"):
    return f"<text x='{x:.1f}' y='{y:.1f}' text-anchor='{anchor}'>{text}</text>"


def _badge(x, y, number):
    circle = f"<circle cx='{x:.1f}' cy='{y:.1f}' r='{BADGE}' fill='{PAPER}' stroke='{INK}'/>"
    return circle + f"<text x='{x:.1f}' y='{y + 4:.1f}' text-anchor='middle' class='number'>{number}</text>"


PAGE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
{refresh}
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>{style}</style>
</head>
<body>
{body}
{script}</body>
</html>
"""

# The colors are made for a light page, and not all of them can be told apart on a dark one
STYLE = f"""
:root {{ color-scheme: light; }}
body {{ margin: 0 auto; padding: 16px; max-width: 1000px; background: {PAPER}; color: {INK};
  font: 15px/1.4 system-ui, sans-serif; }}
header {{ display: flex; flex-wrap: wrap; gap: 4px 14px; align-items: center; }}
h1 {{ font-size: 21px; margin: 0; }}
h2 {{ font-size: 16px; margin: 26px 0 6px; }}
p {{ margin: 4px 0; }}
.state {{ border: 1px solid {INK}; border-radius: 12px; padding: 1px 11px; }}
.running {{ background: {INK}; color: {PAPER}; }}
#news {{ margin-top: 16px; }}
.soft, small, dt {{ color: {SOFT}; }}
progress {{ width: 100%; height: 12px; margin: 10px 0; accent-color: {INK}; }}
dl {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(145px, 1fr)); gap: 10px 18px; margin: 0; }}
dt, small {{ font-size: 13px; }}
dd {{ margin: 0; font-size: 20px; }}
dd small, td small {{ display: block; }}
svg {{ width: 100%; height: auto; display: block; fill: none; }}
svg text {{ fill: {SOFT}; font-size: 12px; }}
svg .number {{ fill: {INK}; font-weight: bold; }}
.key {{ display: flex; flex-wrap: wrap; gap: 2px 16px; font-size: 13px; color: {SOFT}; }}
i {{ display: inline-block; width: 12px; height: 12px; margin-right: 6px; border-radius: 3px; }}
.key b {{ display: inline-block; width: 24px; margin: 0 6px 4px 0; border-top: 3px solid {SOFT}; }}
.key .off {{ border-top: 2px dashed {SOFT}; }}
.key .gap {{ border-top: 2px dotted {ALARM}; }}
.flight {{ display: flex; flex-wrap: wrap; gap: 10px 18px; align-items: center; }}
.view {{ flex: 1 1 290px; max-width: 400px; border: 1px solid {GRID}; }}
ol {{ flex: 1 1 200px; list-style: none; margin: 0; padding: 0; }}
li {{ display: grid; grid-template-columns: 28px 1fr; align-items: center; min-height: 28px; font-size: 14px; }}
li span {{ grid-column: 2; color: {SOFT}; font-size: 13px; }}
li em {{ font: bold 12px/18px system-ui, sans-serif; width: 18px; border: 1px solid {INK}; border-radius: 50%;
  text-align: center; }}
li i {{ width: 5px; height: 26px; margin: 2px 0 2px 7px; }}
.wide {{ overflow-x: auto; }}
table {{ border-collapse: collapse; font-variant-numeric: tabular-nums; }}
th, td {{ text-align: right; padding: 4px 14px; border-bottom: 1px solid {GRID}; white-space: nowrap; }}
th {{ font-weight: 600; }}
th:first-child {{ text-align: left; padding-left: 0; }}
.now {{ outline: 2px solid {INK}; }}
"""

# Says if the page is old: a run that was killed cannot write so itself
SCRIPT = """<script>
const written = {written}, news = document.getElementById("news"), before = news.textContent;
setInterval(() => {{
  const age = Math.round((Date.now() - written) / 1000);
  news.textContent = before + (age < 60 ? "" : ". No news for " + Math.round(age / 60) +
    " min: either one step takes very long, or the run was ended");
}}, 1000);
</script>
"""
