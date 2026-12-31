"""Planet states read from an ephemeris file of JPL."""

import sys

import adapter
import numpy as np
import pytest
from test_physics import random_member

pytest.importorskip("jplephem")
PLANETS = ("Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune", "Pluto")
DATES = (2440600.0, 2462500.0)  # 1970 to 2029


@pytest.fixture(scope="module")
def tables():
    """States from the file and from the tables of this package: (9 planets, 3 axes, dates)."""
    out = []
    for load in (adapter.jpl_table, adapter.planet_table):
        positions, velocities, jd = load(PLANETS, DATES)
        out.append((positions.reshape(9, 3, -1), velocities.reshape(9, 3, -1), jd))
    np.testing.assert_array_equal(out[0][2], out[1][2])
    return out


def test_planets_keep_the_same_distances_as_in_the_tables(tables):
    """Seen from the Earth, which does not depend on where the vectors start: the axes and dates are right."""
    (r, v, _), (table_r, table_v, _) = tables
    gap = np.linalg.norm((r - r[2]) - (table_r - table_r[2]), axis=1).max(axis=1)
    speed = np.linalg.norm((v - v[2]) - (table_v - table_v[2]), axis=1).max(axis=1) * 1000
    assert (gap[:4] < 1).all()  # km
    assert (speed[:4] < 0.001).all()  # m/s
    # The file has the centre of mass of these planets and their moons
    assert (gap[4:8] < 330).all() and gap[8] < 2200
    assert (speed[4:8] < 2.5).all() and speed[8] < 25


def test_tables_start_at_the_barycentre_and_the_file_at_the_sun(tables):
    """The same offset for all planets: the way from the barycentre of the solar system to the Sun.

    If this fails because the tables of the package have become heliocentric, that is good news.
    """
    (r, v, _), (table_r, table_v, _) = tables
    offset = (table_r - r)[:4]
    assert np.linalg.norm(offset - offset[2], axis=1).max() < 1
    distance = np.linalg.norm(offset[2], axis=0)
    assert 1.4e6 < distance.max() < 1.5e6  # km


def semi_major_axis(r, v):
    return 1 / (2 / np.linalg.norm(r, axis=0) - (v**2).sum(axis=0) / adapter.sun_mu_km(None))


def test_orbits_from_the_file_are_ellipses_around_the_sun(tables):
    """The semi-major axis of Mercury and Venus hardly changes, and is the known one."""
    r, v, _ = tables[0]
    for planet, axis in ((0, 57909050), (1, 108208000)):  # km
        axes = semi_major_axis(r[planet], v[planet])
        assert axes.mean() == pytest.approx(axis, rel=1e-4)
        assert np.ptp(axes) < 2e-4 * axis


@pytest.mark.parametrize("name", ["indirect_2", "lt_direct"])
def test_missions_can_use_the_file(mission, name):
    m, tables = adapter.set_algorithms(mission(name)), mission(name)
    adapter.change_input(m, "ephemeris", "jplEphem")
    adapter.change_input(m, "ephemeris_file", adapter.JPL_FILE)
    adapter.rebuild(m)
    np.testing.assert_array_equal(adapter.ephemeris_dates(m), adapter.ephemeris_dates(tables))
    x = random_member(m)
    start, other = adapter.evaluate(m, x).forward_start[0], adapter.evaluate(tables, x).forward_start[0]
    assert 0 < abs(start[0] - other[0]) < 0.011  # DU
    assert adapter.run_island(m, "GA").costs[0] < 1e16


def test_years_after_the_tables_and_after_the_file(mission):
    m = adapter.set_algorithms(mission("lt_direct"))
    adapter.change_input(m, "ephemeris", "jplEphem")
    adapter.change_input(m, "ephemeris_file", adapter.JPL_FILE)
    for years, works in (((2040, 2041), True), ((2049, 2050), False)):
        for name, year in zip(("window1", "window2"), years, strict=True):
            adapter.change_input(m, name, adapter.datetime(year, 1, 1))
        if works:
            adapter.rebuild(m)
            assert adapter.evaluate(m, random_member(m)).cost > 0
        else:
            with pytest.raises(ValueError, match="no planet data"):
                adapter.rebuild(m)


def test_missing_package_is_explained(monkeypatch):
    monkeypatch.setitem(sys.modules, "jplephem.spk", None)
    with pytest.raises(ImportError, match=r"pip install 'pi-mgalt-stops\[jplephem\]'"):
        adapter.jpl_table(["Earth"], DATES)
