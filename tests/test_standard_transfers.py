"""Low-thrust transfers and gravity assists against published values.

The equations are those of the package. The values and their sources are in ``reference/standard``. The
limits are half a unit of the last published digit, unless a comment says why not.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "benchmarks" / "standard"))

import flybys  # noqa: E402
import tops  # noqa: E402
import transfers  # noqa: E402

TRANSFERS = transfers.published()
FLYBYS = flybys.published()


@pytest.mark.parametrize("name", TRANSFERS["minimum_time_constant_acceleration"]["transfers"])
def test_fastest_transfers_between_circular_orbits(name):
    """1 to 39 revolutions, inward and outward."""
    transfer = TRANSFERS["minimum_time_constant_acceleration"]["transfers"][name]
    for acceleration, time, revolutions in transfer["rows"]:
        found = transfers.minimum_time(acceleration, 0.0, transfer["radius"])
        assert found.error < 1e-9
        assert found.time == pytest.approx(time, abs=0.51e-4)
        assert found.angle / 360 == pytest.approx(revolutions, abs=0.51e-4)


def test_largest_orbit_of_bryson_and_ho():
    """From Earth's orbit in a given time, with a mass that decreases."""
    case = TRANSFERS["maximum_radius_earth_mars"]
    found = transfers.maximum_radius(case["thrust"], case["mass_flow"], case["time"])
    assert found.error < 1e-9
    assert found.radius == pytest.approx(case["radius"], abs=0.51e-5)
    # At the optimum a small error of the steering does not change the radius, but it does change the angle
    assert found.angle == pytest.approx(case["angle"], abs=2e-3)


def test_free_steering_beats_steering_with_a_limited_rate():
    """The published optimum may only turn its thrust by 400 degrees per unit of time. This one is free."""
    case = TRANSFERS["minimum_time_earth_mars"]
    fastest = transfers.minimum_time(case["thrust"], case["mass_flow"], case["radius"])
    assert case["time"] * 0.999 < fastest.time < case["time"]
    largest = transfers.maximum_radius(case["thrust"], case["mass_flow"], case["time_given"])
    assert case["largest_radius"] < largest.radius < case["largest_radius"] * 1.001


def test_largest_radius_and_shortest_time_belong_together():
    """The largest orbit within the shortest time to an orbit is that orbit."""
    fastest = transfers.minimum_time(0.1405, 0.07487, 1.525)
    assert transfers.maximum_radius(0.1405, 0.07487, fastest.time).radius == pytest.approx(1.525, abs=1e-9)


def test_largest_final_mass_of_a_transfer_around_the_earth():
    """With the equations of the direct solver: P8 of TOPS, 10 segments and 3 revolutions.

    A random start can end in a worse local optimum, and it depends on the machine which ones do. About every
    third one finds the best.
    """
    problem = tops.published()["mee P8"]
    for seed in range(4010, 4040):
        (mass, *_), gap = tops.maximum_mass(problem, tops.random_start(10, np.random.default_rng(seed)))
        if gap > tops.LARGEST_GAP:
            continue
        assert mass < problem["mass"]["10"] + 1e-7
        if mass > problem["mass"]["10"] - 1e-7:
            return
    pytest.fail("no start found the published optimum")


def test_pioneer_10_at_jupiter():
    """The numbers of the article agree with each other to 1%, so no more can be asked."""
    case = FLYBYS["pioneer_10"]
    periapsis = flybys.periapsis_for("Jupiter", case["turn"], case["relative_speed"])
    after = flybys.fly("Jupiter", periapsis, case["planet_speed"], case["speed_before"], case["direction_before"])
    assert after.relative_speed == pytest.approx(case["relative_speed"], abs=0.05)
    assert after.turn == pytest.approx(case["turn"], abs=1)
    assert after.speed == pytest.approx(case["speed_after"], rel=0.02)
    assert after.direction == pytest.approx(case["direction_after"], abs=1)


def test_probe_at_mars():
    case = FLYBYS["mars_probe"]
    speed = flybys.speed_at_infinity(case["planet_mu"], case["distance"], case["speed"])
    # The package has another gravity for Mars, by 0.02%, which changes the turn by 0.004 degrees
    assert flybys.turn_at("Mars", case["periapsis"], speed) == pytest.approx(case["turn"], abs=0.005)


def test_flyby_on_the_way_from_earth_to_jupiter():
    case = FLYBYS["earth_to_jupiter"]
    periapsis = case["periapsis_in_radii"] * flybys.RADIUS_OF_JUPITER
    assert flybys.turn_at("Jupiter", periapsis, case["relative_speed"]) == pytest.approx(case["turn"], abs=5)
