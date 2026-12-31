"""The planet files of the package against those of the MATLAB version."""

import subprocess
import sys

import adapter
import numpy as np
import pytest


def test_package_holds_the_original_values():
    """All 9 planets and 61 years, bit for bit."""
    script = adapter.REPO_ROOT / "tools" / "convert_planet_data.py"
    done = subprocess.run(
        [sys.executable, script, "--check"], env=adapter.command_environment(), capture_output=True, text=True
    )
    assert done.returncode == 0, done.stderr
    assert "549 yearly files: all values are the same" in done.stdout


@pytest.mark.parametrize("dates", [(2440587.0, 2440600.0), (2462000.0, 2462868.0)])
def test_years_without_planet_data_are_refused(dates):
    with pytest.raises(ValueError, match="no planet data"):
        adapter.planet_table(["Earth"], dates)


AU = 149597870.7  # km


@pytest.mark.parametrize(
    "year, perihelion, aphelion",
    [(2010, 0.9832897, 1.0167020), (2020, 0.9832436, 1.0166943), (2021, 0.9832571, 1.0167292)]
    + [(2024, 0.9833070, 1.0167255), (2029, 0.9832917, 1.0167127)],
)
def test_distance_of_the_earth_from_the_sun(year, perihelion, aphelion):
    """Against the table of F. Espenak, astropixels.com/ephemeris/perap2001.html, which has 7 decimals."""
    start = adapter.to_jd(adapter.datetime(year, 1, 1))
    distance = np.linalg.norm(adapter.planet_table(["Earth"], [start, start + 1])[0], axis=0)
    assert distance.min() == pytest.approx(perihelion * AU, abs=20)
    assert distance.max() == pytest.approx(aphelion * AU, abs=20)


@pytest.mark.parametrize("planet, days, error", [("Mercury", 88, 900), ("Venus", 225, 4000), ("Earth", 365, 9000)])
@pytest.mark.parametrize("year", [1975, 2000, 2025])
def test_orbits_are_ellipses_with_the_sun_at_the_focus(planet, days, error, year):
    """r = p - e.x holds on any orbit around the origin. Seen from the barycentre it is wrong by 60,000 to 260,000 km.

    What is left is the pull of the other planets, and for the Earth 4,700 km from the Moon.
    """
    start = adapter.to_jd(adapter.datetime(year, 1, 1))
    x = adapter.planet_table([planet], [start, start + 1])[0].T[: 4 * days]
    r = np.linalg.norm(x, axis=1)
    terms = np.column_stack((np.ones(len(x)), x[:, :2] / AU))
    fitted = terms @ np.linalg.lstsq(terms, r, rcond=None)[0]
    assert np.abs(fitted - r).max() < error  # km


@pytest.mark.parametrize("planet, error", [("Mercury", 3000), ("Venus", 8000), ("Earth", 200000)])
@pytest.mark.parametrize("year", [1975, 2000, 2025])
def test_two_body_motion_around_the_sun_follows_the_tables(planet, error, year):
    """Velocities are seen from the Sun too: 88 days from any sample, the calculated planet is where the table has it.

    Seen from the barycentre it is off by 400,000 to 17 million km. The Moon moves the Earth by up to 13 m/s.
    """
    start = adapter.to_jd(adapter.datetime(year, 1, 1))
    r, v, _ = adapter.planet_table([planet], [start, start + 1])
    for first in (0, 400, 800):
        last = first + 4 * 88
        end, _ = adapter.two_body_motion(r[:, first], v[:, first], 88 * 86400)
        assert np.linalg.norm(end - r[:, last]) < error  # km
