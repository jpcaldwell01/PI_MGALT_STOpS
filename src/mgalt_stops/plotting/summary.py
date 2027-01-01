"""Everything important on one page."""

import matplotlib.pyplot as plt

from mgalt_stops.colors import INK, ISLANDS, SOFT, short_number
from mgalt_stops.flight import describe_flight
from mgalt_stops.plotting.convergence import draw_costs, draw_propellant
from mgalt_stops.plotting.history import (
    draw_angle,
    draw_mass,
    draw_planets,
    draw_radius,
    draw_speed,
    draw_thrust,
    mark_planets,
)
from mgalt_stops.plotting.style import date_axis, headline, styled
from mgalt_stops.plotting.trajectory import draw_itinerary, draw_view, key

SIZE = 14, 10  # [inches]


@styled
def plot_summary(result, new_figure=plt.figure):
    """Trajectory, itinerary, thrust, mass, convergence and the main numbers."""
    flight = describe_flight(result.problem, result.best)
    views = flight.views
    figure = new_figure(figsize=SIZE, layout="constrained")
    top, bottom = figure.add_gridspec(2, 1, height_ratios=[1.15, 1])
    left, middle, right = top.subgridspec(1, 3, width_ratios=[1, 1, 0.68])
    draw_view(figure.add_subplot(left), flight, views, 0, 300)
    if len(views) == 2:
        draw_view(figure.add_subplot(middle), flight, views, 1, 300)
    else:  # there is room for what only the figure of the time history has otherwise
        _histories(figure, middle, flight, (draw_angle, draw_radius, draw_speed), 4.4 * 72)
    draw_itinerary(figure.add_subplot(right), result, flight)

    left, middle, right = bottom.subgridspec(1, 3, width_ratios=[1.25, 1.0, 0.5])
    _histories(figure, left, flight, (draw_thrust, draw_mass), 5.6 * 72)
    _convergence(figure, middle, result)
    _facts(figure.add_subplot(right), result)
    figure.legend(handles=key(flight), loc="outside lower left", ncols=6)
    headline(figure, result, "summary")
    return figure


def _histories(figure, place, flight, draws, width):
    """Some of the panels of the time history, smaller."""
    rows = place.subgridspec(len(draws) + 1, 1, height_ratios=[0.16] + [1] * len(draws))
    planets = figure.add_subplot(rows[0])
    draw_planets(planets, flight, width, names=False)
    for i, draw in enumerate(draws, 1):
        axes = figure.add_subplot(rows[i], sharex=planets)
        draw(axes, flight)
        axes.set_title(axes.get_title(loc="left").split(":")[0].split(";")[0], fontweight="normal", fontsize=9)
        mark_planets(axes, flight)
        axes.tick_params(labelbottom=i == len(draws))
    date_axis(axes)


def _convergence(figure, place, result):
    """The convergence without its panel for the rounds."""
    goal = result.problem.goal == "propellant"
    if not result.islands:
        return
    rows = place.subgridspec(1 + goal, 1)
    for row, draw in enumerate((draw_costs, draw_propellant)[: 1 + goal]):
        axes = figure.add_subplot(rows[row])
        draw(axes, None, result)
        axes.set_title("Cost, until something is closed" if goal else "Lowest cost of each island in each round")
        if row:
            axes.set_title("Propellant of closed trajectories")
            axes.set_ylabel("Propellant")
        names = dict.fromkeys(result.problem.mission.islands.algorithms)
        marks = [plt.Line2D([], [], color=ISLANDS[name], linewidth=2.2, label=name) for name in names]
        if not row:
            axes.legend(handles=marks, loc="best", fontsize=7.5, bbox_to_anchor=(0, 0, 1, 0.95))  # below the rounds
    axes.set_xlabel("Evaluations")


def _facts(axes, result):
    """The column with the main numbers."""
    mission, best = result.problem.mission, result.best
    thrust = mission.thrust
    engine = {"constant": "on at full thrust or off", "variable": "throttled", "equation": "solar electric"}
    steady = {**engine, "constant": "always on"} if "IN_" in mission.solver else engine
    facts = [
        ("Flight time", f"{best.flight_time:,.0f} days ({best.flight_time / 365.25:.2f} years)"),
        ("Propellant", f"{100 * best.propellant:.2f} % of the mass"),
        ("Mass at launch", f"{thrust.mass:,.0f} kg"),
        ("Mass at arrival", f"{thrust.mass * (1 - best.propellant):,.0f} kg"),
        ("Engine", steady[thrust.method]),
        ("Thrust", f"{thrust.full_thrust:.3g} N" + (" at 1 AU" if thrust.method == "equation" else " at most")),
        ("Specific impulse", f"{thrust.isp:,.0f} s"),
        ("Solver", mission.solver),
        ("Goal", mission.goal),
        ("Cost", short_number(best.cost)),
        ("Evaluations", f"{result.evaluations:,}"),
        ("Run time", run_time(result.seconds)),
    ]
    axes.axis("off")
    for i, (name, value) in enumerate(facts):
        y = 0.97 - i * 0.083
        axes.text(0, y, name, transform=axes.transAxes, va="top", color=SOFT, fontsize=7.8)
        axes.text(0, y - 0.034, value, transform=axes.transAxes, va="top", color=INK, fontsize=9)


def run_time(seconds):
    """Like '5.3 s', '12 min' or '2 h 05 min'."""
    if seconds < 100:
        return f"{seconds:.1f} s"
    minutes = round(seconds / 60)
    return f"{minutes} min" if minutes < 100 else f"{minutes // 60} h {minutes % 60:02} min"
