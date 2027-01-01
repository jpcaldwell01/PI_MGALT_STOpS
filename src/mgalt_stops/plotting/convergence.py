"""How the search came to its result."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter, MaxNLocator

from mgalt_stops.colors import GRID, INK, ISLANDS, PAPER, SOFT
from mgalt_stops.plotting.style import headline, log_axis, percent_axis, styled, threshold

MARKERS = {"DE": "o", "GA": "s", "PSO": "^", "LM": "D", "MBH": "v", "SURROGATE": "P", "GENERATIVE": "X"}
LOWEST = 1e-12  # cost that is drawn. Zero has no place on a logarithmic axis
HIGHEST = 1e12  # more than any trajectory costs that could be calculated


@styled
def plot_convergence(result, new_figure=plt.figure):
    """Lowest cost against the number of evaluations, and what each island found in each round.

    With the goal 'propellant' the closed trajectories have a second row of axes, for what they burn.
    """
    goal = result.problem.goal == "propellant"
    figure = new_figure(figsize=(11.5, 7.5 if goal else 4.9), layout="constrained")
    grid = figure.add_gridspec(1 + goal, 2, width_ratios=[2, 1])
    rows = [[figure.add_subplot(grid[row, column]) for column in range(2)] for row in range(1 + goal)]
    for row, (by_evaluations, by_round) in enumerate(rows):
        draw = draw_propellant if row else draw_costs
        draw(by_evaluations, by_round, result)
        by_evaluations.set_xlabel("Evaluations of all islands together")
        by_round.set_xlabel("Migration round")
    names = list(dict.fromkeys(result.problem.mission.islands.algorithms))
    marks = [
        plt.Line2D([], [], color=ISLANDS[n], marker=MARKERS[n], markeredgecolor=PAPER, linewidth=2, label=n)
        for n in names
    ]
    marks.append(plt.Line2D([], [], color=GRID, linewidth=7, label="Best of all so far"))
    figure.legend(handles=marks, loc="outside lower left", ncols=8)
    headline(figure, result, "convergence")
    return figure


def draw_costs(by_evaluations, by_round, result):
    """Open trajectories, and with the goal 'cost' also closed ones. ``by_round`` may be None."""
    goal = result.problem.goal == "propellant"
    low, high = (1, HIGHEST) if goal else (LOWEST, HIGHEST)
    panels = [axes for axes in (by_evaluations, by_round) if axes]
    for axes in panels:
        axes.set_yscale("log")
    _draw(by_evaluations, by_round, result, low, high)
    text = "closed: cost below 1"
    if result.problem.setup.time_weight:
        text = "surely closed: cost below 1, with that of the flight time"
    for axes, side in zip(panels, ("left", "right"), strict=False):
        bottom, top = axes.get_ylim()
        axes.set_ylim(min(bottom, 0.1 if goal else 0.03), 10 * max(top, 3))  # room for the labels
        log_axis(axes.yaxis)
        threshold(axes, 1, text if side == "left" else "closed", side)
    by_evaluations.set(ylabel="Cost")
    title = "Lowest cost of each island in each round"
    by_evaluations.set_title(title + (", while nothing is closed" if goal else ""))


def draw_propellant(by_evaluations, by_round, result):
    """What closed trajectories burn, and the result of the second stage as a star."""
    _draw(by_evaluations, by_round, result, 0, np.nextafter(1, 0))
    for axes in filter(None, (by_evaluations, by_round)):
        percent_axis(axes.yaxis)
        axes.margins(y=0.12)
    if result.choices:
        x = result.evaluations
        by_evaluations.plot(x, result.best.propellant, "*", color=INK, markersize=12, zorder=5, clip_on=False)
        by_evaluations.annotate(
            f"second stage: {100 * result.best.propellant:.1f} %",
            (x, result.best.propellant),
            xytext=(-9, 0),
            textcoords="offset points",
            ha="right",
            va="center",
            fontsize=8.5,
        )
    by_evaluations.set(ylabel="Propellant (share of the mass at launch)")
    by_evaluations.set_title("Least propellant of the closed trajectories")
    if not any(np.any(island.costs < 1) for islands in result.islands for island in islands):
        by_evaluations.set_yticks([])
        by_evaluations.text(0.5, 0.5, "No closed trajectory", transform=by_evaluations.transAxes, ha="center")


def turns_of(result):
    """Every turn of an island in the order of the run: round, name, evaluations before it, and its convergence."""
    before = 0
    for migration, islands in enumerate(result.islands):
        for name, island in zip(result.problem.mission.islands.algorithms, islands, strict=True):
            yield migration, name, before, island
            before += island.evaluations


def _draw(by_evaluations, by_round, result, low, high):
    """``low`` and ``high`` are the limits of the scores that belong on these axes."""
    best, overall, rounds = np.inf, [], {}
    starts = []
    for migration, name, before, island in turns_of(result):
        if len(starts) == migration:
            starts.append(before)
        evaluations, scores = island.convergence.T
        # The line goes on to the end of the turn, also for evaluations that only measured derivatives
        x = before + np.append(evaluations, island.evaluations)
        scores = np.append(scores, scores[-1])
        shown = np.where((scores >= low) & (scores <= high), scores, np.nan)
        if low == LOWEST:
            shown = np.where(scores < low, low, shown)
        by_evaluations.step(x, shown, where="post", color=ISLANDS[name], linewidth=2.2, zorder=3)
        rounds.setdefault(name, []).append((migration, shown[-1]))
        so_far = np.minimum.accumulate(np.append(best, scores))[1:]
        overall += list(zip(x, so_far, strict=True))
        best = so_far[-1]
    x, lowest = np.array(overall).T
    lowest = np.where(lowest > high, np.nan, np.maximum(lowest, low if low == LOWEST else 0))
    lowest[lowest < low] = np.nan
    by_evaluations.step(x, lowest, where="post", color=GRID, linewidth=7, zorder=1.2)
    for migration, start in enumerate(starts):
        if migration:
            by_evaluations.axvline(start, color=SOFT, linewidth=0.8, zorder=1)
        by_evaluations.annotate(
            f"round {migration}",
            (start, 1),
            xycoords=("data", "axes fraction"),
            xytext=(4, -2),
            textcoords="offset points",
            va="top",
            fontsize=8,
            color=SOFT,
        )
    by_evaluations.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:,.0f}"))
    by_evaluations.xaxis.set_major_locator(MaxNLocator(8 if by_round else 5))
    by_evaluations.set_xlim(0, result.evaluations * 1.01)
    if by_round:
        _draw_rounds(by_round, rounds, len(result.islands))


def _draw_rounds(by_round, rounds, turns):
    """The lowest score of each island at the end of each round."""
    by_round.set_title("Result of each round")
    count = len(rounds)
    for i, (name, found) in enumerate(rounds.items()):
        migrations, scores = np.array(found, dtype=float).T
        by_round.plot(
            migrations + 0.06 * (i - (count - 1) / 2),  # side by side, where several have found the same
            scores,
            color=ISLANDS[name],
            marker=MARKERS[name],
            markersize=7.5,
            markeredgecolor=PAPER,
            linewidth=1.3,
            zorder=3,
        )
    by_round.set_xlim(-0.35, turns - 0.65)
    by_round.xaxis.set_major_locator(MaxNLocator(integer=True))
