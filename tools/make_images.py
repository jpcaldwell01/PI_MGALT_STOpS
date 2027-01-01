"""Makes the images of the README in docs/images, from two short runs with fixed seeds.

    python tools/make_images.py [browser]

With the name of a browser like chromium it also takes the picture of the live page, in the middle of a run.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

from mgalt_stops.missions import get_mission
from mgalt_stops.monitoring import LivePage
from mgalt_stops.optimizer import optimize
from mgalt_stops.plotting import plot_propellant, plot_summary, plot_time_history

FOLDER = Path(__file__).parents[1] / "docs" / "images"
DPI = 90
SIZE = 1040, 1350  # of the live page [pixels]


class Enough(Exception):
    """Stops a run from the inside, when there is enough to see."""

    pass


def main(browser=None):
    """Make all images. Without a ``browser``, the picture of the live page stays as it is."""
    FOLDER.mkdir(parents=True, exist_ok=True)
    least_propellant = get_mission("MGALT_STOpS_T2_DIR_SHORT")
    least_propellant.goal = "propellant"
    save("summary", plot_summary(optimize(get_mission("demo_short"), seed=1)))
    result = optimize(least_propellant, seed=1)
    save("time_history", plot_time_history(result))
    save("propellant", plot_propellant(result))
    if browser:
        picture_of_live_page(browser)


def save(name, figure):
    """Write a figure to the folder of the images."""
    figure.savefig(FOLDER / f"{name}.png", dpi=DPI)


def picture_of_live_page(browser):
    """Stop a run in its second round, and let a browser without a window take a picture of the page."""
    with tempfile.TemporaryDirectory() as folder:
        page = LivePage(Path(folder) / "run.html", interval=0)

        def stop_early(progress):
            page(progress)
            if (progress.migration, progress.algorithm, progress.step) == (1, "LM", 10):
                raise Enough

        try:
            optimize(get_mission("demo_short"), seed=1, on_progress=stop_early)
        except Enough:
            page.interval = 3600  # so that the browser does not load it again before the picture
            page._write("Running")
        size = "--window-size={},{}".format(*SIZE)
        picture = f"--screenshot={FOLDER / 'live_page.png'}"
        options = ["--headless", "--hide-scrollbars", size, picture]
        subprocess.run([browser, *options, page.file.as_uri()], check=True, stderr=subprocess.DEVNULL)


if __name__ == "__main__":
    main(*sys.argv[1:])
