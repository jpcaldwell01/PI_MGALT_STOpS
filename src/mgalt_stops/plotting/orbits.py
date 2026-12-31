"""Plots of the best trajectory and its thrust angle."""
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import odeint

from mgalt_stops.ephemeris.constants import AU, BODIES, SECONDS_PER_DAY, SUN_MU
from mgalt_stops.ephemeris.two_body import two_body_rates
from mgalt_stops.solvers.result import SegmentedArc

SUN_COLOR = (0.95, 0.95, 0)
ARROW_COLOR = (0, 0.5, 0)
ORBIT_MARGIN = 1.01     # draws a little more than one revolution, so that the orbits close
TERMINAL = {"color": "black", "marker": "d", "linestyle": "none"}


def leg_colors():
    """One color for each body. Leg i has the color of its arrival body."""
    return plt.rcParams["axes.prop_cycle"].by_key()["color"]


def plot_trajectory(result):
    """Orbits of the planets and the trajectory, seen from above the ecliptic."""
    mission, legs = result.problem.mission, result.best.legs
    colors = leg_colors()
    figure, axes = plt.subplots()
    axes.plot(0, 0, ".", color=SUN_COLOR, markersize=40, label="Sun")
    planets = [legs[0].departure_planet] + [leg.arrival_planet for leg in legs]
    for i, (name, planet) in enumerate(zip(mission.bodies, planets, strict=True)):
        _draw_planet(axes, name, planet, colors[i])
        if i < len(legs):
            _draw_leg(axes, legs[i], colors[i + 1], f"Transfer {name} to {mission.bodies[i + 1]}")
    axes.plot([], [], label="Terminal Points", **TERMINAL)
    axes.set(title=f"Low-Thrust Trajectory ({mission.solver})", xlabel="X Position (AU)", ylabel="Y Position (AU)")
    axes.set_aspect(1)
    axes.grid()
    axes.legend(loc="center left", bbox_to_anchor=(1, 0.5))
    figure.set_layout_engine("tight")
    return figure


def _draw_planet(axes, name, state, color):
    body = BODIES[name]
    x, y = state[:2] / AU
    axes.plot(x, y, ".", color=color, markersize=20, label=name)
    circle = np.radians(np.arange(361))
    radius = body.soi_diameter / 2 / AU
    axes.plot(x + radius * np.cos(circle), y + radius * np.sin(circle), "k--")
    times = np.linspace(0, body.period * ORBIT_MARGIN * SECONDS_PER_DAY, 500)
    orbit = odeint(two_body_rates, state, times, args=(SUN_MU,)) / AU
    axes.plot(orbit[:, 0], orbit[:, 1], "k--")


def _draw_leg(axes, leg, color, label):
    for arc in (leg.forward, leg.backward):
        x, y = _cartesian(arc.states[:, -5:])
        axes.plot(x, y, color=color, linewidth=2, label=label if arc is leg.forward else None)
        axes.plot(x[-1], y[-1], **TERMINAL)
        if isinstance(arc, SegmentedArc):
            _draw_thrust(axes, arc)


def _draw_thrust(axes, arc):
    """An arrow at the start of each segment that thrusts, a circle at the others."""
    x, y = _cartesian(arc.segment_starts)
    on = arc.thrust != 0
    direction = np.radians(arc.segment_starts[:, 1] + 90 - arc.angle)
    axes.plot(x[on], y[on], ".", color=ARROW_COLOR)
    axes.plot(x[~on], y[~on], "o", color=ARROW_COLOR, markersize=5)
    axes.quiver(x[on], y[on], np.cos(direction[on]), np.sin(direction[on]), color=ARROW_COLOR, width=0.002, scale=30)


def _cartesian(states):
    radius, angle = states[:, 0], np.radians(states[:, 1])
    return radius * np.cos(angle), radius * np.sin(angle)


def plot_thrust_angle(result):
    """Angle between the thrust and the direction of flight, from departure to arrival."""
    mission, legs = result.problem.mission, result.best.legs
    colors = leg_colors()
    figure, axes = plt.subplots()
    departure = 0
    for i, leg in enumerate(legs):
        label = f"Transfer {mission.bodies[i]} to {mission.bodies[i + 1]}"
        # The backward arc runs from the arrival (time 2 * half) to the match point
        half = leg.forward.times[-1]
        for arc, start in ((leg.forward, departure), (leg.backward, departure + half)):
            times, angles = _thrust_angles(arc)
            axes.plot(start + times, angles, color=colors[i + 1], linewidth=2, label=label)
            label = None    # once in the legend is enough
            axes.plot(start + times[-1], angles[-1], **TERMINAL)
        departure += 2 * half
    axes.plot([], [], label="Terminal Points", **TERMINAL)
    lowest = -45 if isinstance(legs[0].forward, SegmentedArc) else 0
    axes.set(title=f"Thruster Pointing Angle ({mission.solver})", xlabel="Time (TU)", ylabel=r"$\phi$ (deg)",
             ylim=(lowest, 360), yticks=range(lowest, 361, 45))
    axes.grid()
    axes.legend(loc="center left", bbox_to_anchor=(1, 0.5))
    figure.set_layout_engine("tight")
    return figure


def _thrust_angles(arc):
    """Times and angles [deg] of an arc, with steps between the segments of the direct solver."""
    if isinstance(arc, SegmentedArc):
        return arc.segment_times.ravel(), np.repeat(arc.angle, 2)
    radial, tangential = -arc.states[:, 0], -arc.states[:, 1]
    return arc.times, np.degrees(np.arctan2(radial, tangential)) % 360
