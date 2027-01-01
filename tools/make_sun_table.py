"""Make the table of the Sun that turns the barycentric planet tables into heliocentric ones.

    python tools/make_sun_table.py           # write src/mgalt_stops/ephemeris/data/Sun.npz and check it
    python tools/make_sun_table.py --check   # only check

Position and velocity of the Sun from the barycentre of the solar system, in the ecliptic axes and at the
dates of the planet tables, from JPL's ephemeris DE432s (PlanetData/de432s.bsp, 1949 to 2050). The planet
tables are from the same generation of JPL ephemerides: Mercury to Mars differ from that file by less than 1 km.
Needs the package jplephem.
"""

import argparse
from pathlib import Path

import numpy as np

from mgalt_stops.ephemeris.constants import BODIES
from mgalt_stops.ephemeris.spk import SUN, barycentric_state, to_ecliptic
from mgalt_stops.ephemeris.tables import DATA, FIRST_JD, LAST_JD, load_ephemeris

FILE = Path(__file__).resolve().parents[1] / "PlanetData" / "de432s.bsp"
ROUNDING = 2e-15  # relative, of one subtraction and one addition


def sun_table(jd):
    """The table of the Sun [km, km/s] at the Julian dates ``jd``, from the ephemeris file."""
    from jplephem.spk import SPK

    with SPK.open(str(FILE)) as kernel:
        positions, velocities = to_ecliptic(barycentric_state(kernel, SUN, jd))
    return {"jd": jd, "positions": positions, "velocities": velocities}


def check(expected):
    """What is wrong with the stored table, and whether the original vectors can be had back."""
    problems = []
    with np.load(DATA / "Sun.npz") as stored:
        sun = {name: stored[name] for name in stored.files}
    for name, allowed in (("jd", 0), ("positions", 1e-6), ("velocities", 1e-12)):  # other processors round otherwise
        if sun[name].shape != expected[name].shape or np.abs(sun[name] - expected[name]).max() > allowed:
            problems.append(f"Sun: {name}")
    for body in BODIES:
        heliocentric = load_ephemeris([body], FIRST_JD, LAST_JD)
        with np.load(DATA / f"{body}.npz") as original:
            for name in ("positions", "velocities"):
                size = np.abs(original[name]) + np.abs(sun[name])
                back = getattr(heliocentric, name) + sun[name]
                if (np.abs(back - original[name]) > ROUNDING * size).any():
                    problems.append(f"{body}: {name}")
    return problems


def main():
    """Write the table, unless asked only to check, and check it."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true", help="write nothing")
    with np.load(DATA / "Earth.npz") as earth:
        expected = sun_table(earth["jd"])
    if not parser.parse_args().check:
        np.savez(DATA / "Sun.npz", **expected)
    problems = check(expected)
    if problems:
        raise SystemExit("Wrong: " + ", ".join(problems))
    print(
        f"Sun: {len(expected['jd'])} samples. With them, all {len(BODIES)} heliocentric tables give the originals back"
    )


if __name__ == "__main__":
    main()
