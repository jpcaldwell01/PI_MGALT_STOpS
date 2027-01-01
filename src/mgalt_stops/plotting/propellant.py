"""Propellant against flight time for all closed trajectories."""

from dataclasses import replace

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator

from mgalt_stops.colors import FAINT, SERIES
from mgalt_stops.ephemeris.dates import from_jd
from mgalt_stops.plotting.style import HALO, Placer, headline, percent_axis, styled
from mgalt_stops.problem import evaluate_all

DAYS_PER_YEAR = 365.25
WIDTH, HEIGHT = 500, 280  # of the axes, about [points]
LEAST_DAYS, LEAST_SHARE = 20, 0.01  # that the axes span


def closed_trajectories(result):
    """Flight times [days] and propellant, as a share of the mass at launch, of what the islands returned."""
    problem = result.problem
    found = [island for islands in result.islands for island in islands]
    if not found:
        return np.empty((2, 0))
    members = np.vstack([island.members for island in found])
    scores = np.concatenate([island.costs for island in found])
    if problem.goal != "propellant":
        # The costs of these do not say what they burn
        members = np.unique(members[scores <= _highest_cost(problem)], axis=0)
        if not len(members):
            return np.empty((2, 0))
        scores, _ = replace(problem, goal="propellant").scores(evaluate_all(problem, members))
    closed = scores < 1
    days = np.sum(members[:, problem.setup.genes.time_of_flight], axis=1)
    return np.unique(np.array([days[closed], scores[closed]]), axis=1)


def _highest_cost(problem):
    """Of a closed trajectory: the difference from the wanted flight times may cost more than the gaps."""
    return np.inf if problem.setup.time_weight else 1


@styled
def plot_propellant(result, new_figure=plt.figure):
    """With the goal 'propellant' also the choices of the report, each with its numbers."""
    days, burned = closed_trajectories(result)
    figure = new_figure(figsize=(8, 5.2), layout="constrained")
    axes = figure.add_subplot()
    axes.plot(
        days, burned, "o", color=FAINT, markersize=4, markeredgewidth=0, label=f"{len(days)} closed, by the islands"
    )
    chosen = result.choices or ([result.best] if result.problem.is_closed(result.best) else [])
    x, y = [choice.flight_time for choice in chosen], [choice.propellant for choice in chosen]
    label = "Choices after the second stage" if result.choices else "Best trajectory, by its cost"
    axes.plot(x, y, "o-", color=SERIES[0], markersize=9, markeredgecolor="white", linewidth=1.2, label=label)
    axes.set(
        xlim=_limits(np.append(days, x), LEAST_DAYS),
        ylim=_limits(np.append(burned, y), LEAST_SHARE),
        xlabel="Flight time (days)",
        ylabel="Propellant (share of the mass at launch)",
    )
    percent_axis(axes.yaxis)
    axes.xaxis.set_major_locator(MaxNLocator(8, integer=True))
    axes.xaxis.set_major_formatter("{x:,.0f}")
    _name(axes, chosen, np.pi / 4 if result.choices else 3 * np.pi / 4)
    figure.legend(loc="outside lower left", ncols=2)
    headline(figure, result, "propellant and flight time")
    return figure


def _limits(values, least):
    """Of an axis: with a margin, and not so close together that only rounding is left to see."""
    middle, half = (np.min(values) + np.max(values)) / 2, max(0.62 * np.ptp(values), least / 2)
    return middle - half, middle + half


def _name(axes, chosen, direction):
    """Numbers beside each choice, where there is room."""
    (left, right), (bottom, top) = axes.get_xlim(), axes.get_ylim()
    unit = np.array([WIDTH / (right - left), HEIGHT / (top - bottom)])  # points
    places = [np.array([choice.flight_time - left, choice.propellant - bottom]) * unit for choice in chosen]
    placer = Placer(1, (WIDTH, HEIGHT))
    placer.boxes += [(*place, 10, 10) for place in places]
    for start, end in zip(places, places[1:], strict=False):  # the line between them
        placer.boxes += [(*point, 3, 3) for point in np.linspace(start, end, 60)]
    for choice, place in zip(chosen, places, strict=True):
        text = (
            f"{100 * choice.propellant:.1f} %, {choice.flight_time:,.0f} days "
            f"({choice.flight_time / DAYS_PER_YEAR:.2f} years)\nlaunch {from_jd(choice.dates[0, 0]):%d %b %Y}"
        )
        size = np.array([160, 24])
        offset = placer.place(*place, *size, 6, direction)
        axes.annotate(
            text,
            (choice.flight_time, choice.propellant),
            xytext=offset,
            textcoords="offset points",
            ha="center",
            va="center",
            fontsize=8.5,
            path_effects=HALO,
            zorder=5,
        )
