"""Plot of the costs of both legs of a mission with one flyby."""

import matplotlib.pyplot as plt

COLORS = {
    "GA": "red",
    "DE": "blue",
    "PSO": "cyan",
    "MBH": "green",
    "LM": "orange",
    "SURROGATE": "purple",
    "GENERATIVE": "brown",
}


def plot_leg_costs(result):
    """Cost of the first leg against the second, for everything the last migration evaluated."""
    mission = result.problem.mission
    figure, axes = plt.subplots()
    for name, island in zip(mission.islands.algorithms, result.islands[-1], strict=True):
        axes.loglog(island.all_leg_costs[:, 0], island.all_leg_costs[:, 1], "x", color=COLORS[name], label=name)
    first, second, third = mission.bodies[:3]
    axes.set(
        title=f"Costs of migration {mission.islands.migrations}",
        xlabel=f"Cost {first} to {second}",
        ylabel=f"Cost {second} to {third}",
    )
    axes.legend()
    return figure
