"""What the single legs cost in the last round."""

import matplotlib.pyplot as plt
import numpy as np

from mgalt_stops.colors import FAINT, INK, ISLANDS, PAPER, SOFT
from mgalt_stops.plotting.convergence import HIGHEST, LOWEST, MARKERS
from mgalt_stops.plotting.style import headline, log_axis, styled, threshold

COLUMNS = 4


@styled
def plot_leg_costs(result, new_figure=plt.figure):
    """For two legs the cost of one against the other, and for more legs the spread for each of them.

    Shows everything that the islands evaluated in the last migration. With the goal 'propellant' these are scores,
    see ``Problem.scores``: a closed leg counts as what it burns.
    """
    plot = _plot_pairs if result.problem.mission.legs == 2 else _plot_spread
    figure = plot(result, new_figure)
    headline(figure, result, "cost of each leg in the last round")
    return figure


def _islands(result):
    """Name and leg costs (members, legs) of every island in the last round, without failed integrations."""
    for name, island in zip(result.problem.mission.islands.algorithms, result.islands[-1], strict=True):
        costs = island.all_leg_costs
        yield name, np.maximum(costs[np.all(costs < HIGHEST, axis=1)], LOWEST)


def _quantity(result):
    """What is drawn, and from where on a leg is closed."""
    if result.problem.goal == "propellant":
        return "Cost, or propellant share if closed,", 1 / result.problem.mission.legs
    return "Cost", 1


def _plot_pairs(result, new_figure):
    """A panel for each island: the cost of the second leg against that of the first."""
    islands = list(_islands(result))
    bodies = result.problem.mission.bodies
    quantity, closed = _quantity(result)
    columns = min(COLUMNS, len(islands))
    rows = -(-len(islands) // columns)
    figure = new_figure(figsize=(max(3.1 * columns, 5) + 0.3, 3.2 * rows + 0.8), layout="constrained")
    panels = figure.subplots(rows, columns, sharex=True, sharey=True, squeeze=False)
    everything = np.vstack([costs for _, costs in islands])
    for panel, (name, costs) in zip(panels.ravel(), islands, strict=False):
        panel.loglog(*everything.T, ".", color=FAINT, alpha=0.35, markersize=2, markeredgewidth=0, rasterized=True)
        panel.loglog(*costs.T, ".", color=ISLANDS[name], markersize=3.5, markeredgewidth=0, rasterized=True)
        panel.axhline(closed, color=SOFT, linewidth=1, dashes=(5, 3))
        panel.axvline(closed, color=SOFT, linewidth=1, dashes=(5, 3))
        panel.set_title(name)
        log_axis(panel.xaxis, 6)
        log_axis(panel.yaxis, 7)
    for panel in panels.ravel()[len(islands) :]:
        panel.axis("off")
        panels[-2, list(panels[-1]).index(panel)].tick_params(labelbottom=True)
    figure.supxlabel(f"{quantity} {bodies[0]} to {bodies[1]}", color=SOFT, fontsize=9)
    figure.supylabel(f"{quantity} {bodies[1]} to {bodies[2]}", color=SOFT, fontsize=9)
    return figure


def _plot_spread(result, new_figure):
    """From the lowest to the middle cost of each leg."""
    islands = list(_islands(result))
    bodies, legs = result.problem.mission.bodies, result.problem.mission.legs
    quantity, closed = _quantity(result)
    figure = new_figure(figsize=(max(1.9 * legs, 6) + 1, 4.9), layout="constrained")
    axes = figure.add_subplot()
    axes.set_yscale("log")
    for i, (name, costs) in enumerate(islands):
        x = np.arange(legs) + 0.11 * (i - (len(islands) - 1) / 2)
        axes.vlines(x, np.min(costs, axis=0), np.median(costs, axis=0), color=ISLANDS[name], linewidth=2.2)
        style = {"color": ISLANDS[name], "marker": MARKERS[name], "markersize": 7, "markeredgecolor": PAPER}
        axes.plot(x, np.min(costs, axis=0), linestyle="none", zorder=3, label=name, **style)
    for leg, cost in enumerate(np.maximum(result.best.leg_costs, LOWEST)):
        label = "Best trajectory" if leg == 0 else None
        if result.problem.goal == "cost":
            axes.plot([leg - 0.42, leg + 0.42], [cost, cost], color=INK, linewidth=1.2, label=label)
    bottom, top = axes.get_ylim()
    axes.set_ylim(min(bottom, 0.1), max(top, 30))
    log_axis(axes.yaxis)
    threshold(axes, closed, "closed", side="right")
    axes.set_xticks(range(legs), [f"{start}\nto {end}" for start, end in zip(bodies, bodies[1:], strict=False)])
    axes.grid(False, axis="x")
    axes.set(ylabel=quantity.rstrip(","), xlim=(-0.5, legs - 0.5))
    axes.set_title("Marker: lowest of all trajectories. End of the line: median", fontweight="normal")
    figure.legend(loc="outside lower left", ncols=8)
    return figure
