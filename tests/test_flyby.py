"""The gravity assist: a hyperbola around the planet turns the velocity relative to it."""

import adapter
import numpy as np
import pytest
from scipy.integrate import solve_ivp

MARS, JUPITER = 1, 2  # bodies of the mission used here
AU = 1.496e8  # km


@pytest.fixture
def flyby(mission):
    """flyby(v_infinity, ...) -> v_infinity after it, and the periapsis radius. Planet with an inclined orbit."""
    m = mission("indirect_2")
    r, v = np.array([1.2, 0.8, 0.03]) * AU, np.array([-13.0, 21.0, 0.6])  # km, km/s

    def fly(v_infinity, coefficient=0.0, mu=None, r=r, v=v, body=MARS):
        out = adapter.gravity_assist(m, body, r, v, v + v_infinity, coefficient, mu)
        return out["v_out"] - v, out["periapsis"][0]

    fly.normal = np.cross(r, v) / np.linalg.norm(np.cross(r, v))
    fly.mu = {b: adapter.constants_for(["Mars", "Jupiter"])[f"{b}_mu"] for b in ("Mars", "Jupiter")}
    return fly


def random_directions(count, flat=None):
    """Unit vectors in space, or across the vector ``flat``."""
    vectors = np.random.default_rng(1).normal(size=(count, 3))
    if flat is not None:
        vectors -= np.outer(vectors @ flat, flat)
    return vectors / np.linalg.norm(vectors, axis=1, keepdims=True)


def angle(a, b):
    """Between two vectors [rad], exact for small angles too."""
    return np.arctan2(np.linalg.norm(np.cross(a, b)), a @ b)


def largest_turn(periapsis, speed, mu):
    return 2 * np.arcsin(1 / (1 + periapsis * speed**2 / mu))


def test_without_gravity_the_velocity_stays(flyby):
    """Whatever its direction: to the Sun or away from it, faster or slower than the planet, out of its plane."""
    for direction in random_directions(50):
        np.testing.assert_allclose(flyby(3 * direction, mu=1e-9)[0], 3 * direction, rtol=0, atol=1e-6)


@pytest.mark.parametrize("coefficient", [0.0, 1e-3, 0.02, 1.0])
def test_the_velocity_turns_by_the_angle_of_the_hyperbola_and_keeps_its_length(flyby, coefficient):
    for direction in random_directions(50):
        for speed in (0.5, 3.0, 9.0):
            out, periapsis = flyby(speed * direction, coefficient)
            assert np.linalg.norm(out) == pytest.approx(speed, rel=1e-12)
            assert angle(direction, out) == pytest.approx(largest_turn(periapsis, speed, flyby.mu["Mars"]), rel=1e-9)


def test_the_turn_is_counterclockwise_and_across_the_orbit_of_the_planet(flyby):
    """In the direction in which the planet goes around the Sun. Seen from there, a turn has no preferred place."""
    turns = []
    for direction in random_directions(50, flyby.normal):
        out, _ = flyby(3 * direction, 0.01)
        axis = np.cross(direction, out)
        assert axis @ flyby.normal > 0
        assert np.linalg.norm(np.cross(axis, flyby.normal)) < 1e-12 * 3
        turns.append(angle(direction, out))
    assert np.ptp(turns) < 1e-12


def test_velocity_across_the_orbit_plane(flyby):
    """The turn lies in the plane through v_infinity that is closest to the orbit of the planet."""
    n = flyby.normal
    for direction in random_directions(50):
        out, _ = flyby(3 * direction, 0.01)
        turn = angle(direction, out)
        assert out @ n == pytest.approx(np.cos(turn) * 3 * (direction @ n), abs=1e-12)
    np.testing.assert_allclose(flyby(3 * n)[0], 3 * n)  # no plane is closest, so there is no turn


def test_no_velocity_relative_to_the_planet(flyby):
    np.testing.assert_array_equal(flyby(np.zeros(3))[0], 0)


def test_mirrored_orbits_have_mirrored_flybys(flyby):
    """A mirror turns the way around the Sun, and with it the side of the planet."""
    r, v, mirror = np.array([1.2, 0.8, 0.03]) * AU, np.array([-13.0, 21.0, 0.6]), np.array([1, -1, 1])
    for direction in random_directions(20):
        out, _ = flyby(3 * direction, 0.01, r=r, v=v)
        mirrored, _ = flyby(3 * direction * mirror, 0.01, r=r * mirror, v=v * mirror)
        np.testing.assert_allclose(mirrored, out * mirror, rtol=0, atol=1e-12)


def test_high_and_fast_flybys_turn_less(flyby):
    direction = random_directions(1)[0]
    by_height = [angle(direction, flyby(3 * direction, c)[0]) for c in np.linspace(0, 1, 20)]
    by_speed = [angle(direction, flyby(s * direction, 0.01)[0]) for s in np.linspace(0.1, 10, 20)]
    assert (np.diff(by_height) < 0).all()
    assert (np.diff(by_speed) < 0).all()


@pytest.mark.parametrize("speed, coefficient", [(3.0, 0.0), (1.0, 0.01), (6.0, 0.002)])
def test_same_turn_as_an_integrated_hyperbola(flyby, speed, coefficient):
    """Fly past the planet, which stays to the left. The turn from far away to far away is that of the model."""
    mu, plane = flyby.mu["Mars"], random_directions(3, flyby.normal)
    for ahead in plane:
        out, periapsis = flyby(speed * ahead, coefficient)
        right = np.cross(ahead, flyby.normal)
        miss = periapsis * np.sqrt(1 + 2 * mu / (periapsis * speed**2))  # impact parameter, from energy and momentum
        far = 3e4 * miss
        start = np.concatenate((miss * right - far * ahead, speed * ahead))

        def rates(t, y):
            return np.concatenate((y[3:], -mu * y[:3] / np.linalg.norm(y[:3]) ** 3))

        path = solve_ivp(rates, (0, 2 * far / speed), start, "DOP853", rtol=1e-12, atol=1e-9)
        distance = np.linalg.norm(path.y[:3], axis=0)
        assert distance.min() == pytest.approx(periapsis, rel=0.1)
        np.testing.assert_allclose(path.y[3:, -1], out, rtol=0, atol=1e-3 * speed)


def test_pioneer_10_at_jupiter(flyby):
    """The real flyby of December 1973: J. A. Van Allen, Gravitational assist in celestial mechanics - a tutorial,
    American Journal of Physics 71 (2003) 448. Angles are counterclockwise from the direction Sun to planet.

    Before: 9.8 km/s at 49 deg. Jupiter: 13.5 km/s at 90 deg. Closest approach: 202,700 km, behind the planet.
    After: 22.4 km/s at 83 deg. The turn was 116 deg. The model gives 125 deg, because the real velocities were
    not taken infinitely far away, and the path was not quite in the plane.
    """
    r, v = np.array([5.05 * AU, 0.0, 0.0]), np.array([0.0, 13.5, 0.0])
    before = 9.8 * np.array([np.cos(np.radians(49)), np.sin(np.radians(49)), 0.0])
    lowest, soi = (adapter.constants_for(["Jupiter"])[f"Jupiter_{name}"] for name in ("rp", "SOI"))
    out, periapsis = flyby(before - v, (202700 - lowest) / (soi - lowest), r=r, v=v, body=JUPITER)
    after = v + out
    assert periapsis == pytest.approx(202700)
    assert np.linalg.norm(after) == pytest.approx(22.4, rel=0.01)
    assert np.degrees(np.arctan2(after[1], after[0])) == pytest.approx(83, abs=5)
