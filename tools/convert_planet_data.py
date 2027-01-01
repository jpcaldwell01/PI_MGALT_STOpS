"""Convert the yearly planet files of the MATLAB version to one .npz file per planet.

    python tools/convert_planet_data.py           # write src/mgalt_stops/ephemeris/data/*.npz and check them
    python tools/convert_planet_data.py --check   # only check that both hold the same values, bit for bit

The .mat files in PlanetData/Horizons hold vectors from JPL Horizons for one planet and calendar year.
Their fourth variable, DATE, repeats the Julian dates as text and is left out.
"""

import argparse
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from mgalt_stops.ephemeris.constants import BODIES

REPOSITORY = Path(__file__).resolve().parents[1]
YEARLY = REPOSITORY / "PlanetData" / "Horizons"
PACKAGE = REPOSITORY / "src" / "mgalt_stops" / "ephemeris" / "data"
YEARS = range(1970, 2031)


def yearly_values(body):
    """All samples of a planet: Julian dates, positions [km] and velocities [km/s]."""
    files = [loadmat(YEARLY / f"{body}_{year}.mat", variable_names=["JD", "R", "V"]) for year in YEARS]
    return {
        "jd": np.concatenate([file["JD"].ravel() for file in files]),
        "positions": np.hstack([file["R"] for file in files]),
        "velocities": np.hstack([file["V"] for file in files]),
    }


def differences(body):
    """What is not the same, bit for bit, in the .npz file."""
    expected = yearly_values(body)
    with np.load(PACKAGE / f"{body}.npz") as stored:
        if set(stored.files) != set(expected):
            return [f"{body}: variables {stored.files}"]
        return [
            f"{body}: {name}"
            for name, values in expected.items()
            if (stored[name].dtype, stored[name].shape) != (values.dtype, values.shape)
            or stored[name].tobytes() != values.tobytes()
        ]


def main():
    """Write the tables, unless asked only to check, and compare them with the yearly files."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true", help="write nothing")
    if not parser.parse_args().check:
        PACKAGE.mkdir(exist_ok=True)
        for body in BODIES:
            np.savez(PACKAGE / f"{body}.npz", **yearly_values(body))  # not compressed: loads 6 times faster
    wrong = [text for body in BODIES for text in differences(body)]
    if wrong:
        raise SystemExit("Not the same: " + ", ".join(wrong))
    print(f"{len(BODIES)} planets, {len(BODIES) * len(YEARS)} yearly files: all values are the same, bit for bit")


if __name__ == "__main__":
    main()
