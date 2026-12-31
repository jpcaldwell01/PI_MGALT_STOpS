"""Figures of a finished run."""

from mgalt_stops.plotting.costs import plot_leg_costs
from mgalt_stops.plotting.orbits import plot_thrust_angle, plot_trajectory


def plot_result(result):
    """All figures of a run, by name."""
    figures = {}
    if result.best.legs:
        figures["trajectory"] = plot_trajectory(result)
        figures["thrust_angle"] = plot_thrust_angle(result)
    if result.problem.mission.legs > 1:
        figures["leg_costs"] = plot_leg_costs(result)
    return figures
