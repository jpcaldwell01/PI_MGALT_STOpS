"""Follow a run with a function of your own, which gets every step of every island."""

from mgalt_stops.missions import get_mission
from mgalt_stops.optimizer import optimize
from mgalt_stops.progress import Progress


def show(progress: Progress):
    """Print the lowest cost of each step. This is where your own code goes."""
    print(f"{progress.algorithm:3} {progress.phase} {progress.step}/{progress.steps}: {progress.best_cost:.4g}")


if __name__ == "__main__":
    optimize(get_mission("demo_short"), seed=1, on_progress=show)
