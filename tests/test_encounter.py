"""Passing through the sphere of influence of the target, the feasibility of MBH with forward shooting."""

import adapter
import numpy as np
import pytest
from reference_data import OCTAVE
from test_physics import random_member

CROSSINGS = list(zip(OCTAVE["inputs"]["crossings"], OCTAVE["outputs"]["crossings"], strict=True))


def original(number):
    inputs, outputs = CROSSINGS[number]
    path = np.hstack((inputs["position"], inputs["velocity"]))
    found, state = adapter.first_entry(path, inputs["center"], inputs["radius"])
    return inputs, outputs, found, state


@pytest.mark.parametrize("number", [0, 1, 2])
def test_same_entry_as_the_matlab_files(number):
    _, expected, found, state = original(number)
    assert found == expected["crosses"]
    if found:
        np.testing.assert_allclose(state, np.ravel(expected["values"]), rtol=1e-12)


def test_entry_and_not_exit_if_a_step_goes_right_through():
    """MATLAB returned the exit if the path went towards larger x."""
    inputs, expected, found, state = original(3)
    assert found and expected["crosses"]
    start, end = np.array(inputs["position"])
    exit_point = np.array(expected["values"][0])
    for point in (state[:2], exit_point):
        assert np.linalg.norm(point - inputs["center"]) == pytest.approx(inputs["radius"], rel=1e-12)
    assert np.linalg.norm(state[:2] - start) < np.linalg.norm(exit_point - start) < np.linalg.norm(end - start)


def test_paths_with_constant_x_are_seen():
    """MATLAB divided by the change in x."""
    inputs, expected, found, state = original(4)
    assert found and not expected["crosses"]
    x, y = inputs["center"]
    np.testing.assert_allclose(state[:2], [1.48, y - np.sqrt(inputs["radius"] ** 2 - (x - 1.48) ** 2)], rtol=1e-12)


def test_random_paths_against_many_points():
    for _ in range(300):
        path = np.random.uniform(-1, 1, (5, 4))
        center, radius = np.random.uniform(-1, 1, 2), 0.3
        share = np.linspace(0, 4, 40001)
        dense = np.column_stack([np.interp(share, range(5), column) for column in path.T])
        inside = np.flatnonzero(np.linalg.norm(dense[:, :2] - center, axis=1) <= radius)
        found, state = adapter.first_entry(path, center, radius)
        if len(inside):
            assert found
            np.testing.assert_allclose(state, dense[inside[0]], rtol=0, atol=1e-3)
        elif found:  # it touches the circle between two of the many points
            assert np.linalg.norm(dense[:, :2] - center, axis=1).min() < radius + 1e-6


def test_cartesian_path_follows_the_flight(mission):
    """The velocity is the derivative of the position. MATLAB used the tangential velocity as an angle."""
    m = mission("lt_direct")
    x = random_member(m)
    x[1:-1:2] = 0
    points = adapter.trajectory_points(m, x)
    path = adapter.cartesian_path(points)
    step = x[-1] * 86400 / adapter.TU / m.spec["thrust"]["Nseg"] / 399
    first = path[:400]  # one segment
    np.testing.assert_allclose((first[2:, :2] - first[:-2, :2]) / (2 * step), first[1:-1, 2:], rtol=0, atol=1e-5)


@pytest.mark.parametrize(
    "case",
    [
        (inputs, outputs)
        for inputs, outputs in zip(OCTAVE["inputs"]["trajectories"], OCTAVE["outputs"]["trajectories"], strict=True)
        if inputs["OPT"]["thrust"]["thrust_method"] != "equation" and inputs["OPT"]["cost"]["Theta"]
    ],
)
def test_same_trajectories_pass_as_in_matlab(case):
    inputs, expected = case
    m = adapter.octave_mission(inputs)
    factor = OCTAVE["inputs"]["soi_factor"]
    assert adapter.is_flight_feasible(m, inputs["member"], factor - 1) == expected["crosses_soi"]


@pytest.mark.parametrize("name", ["lt_indirect", "lt_direct"])
def test_feasible_if_the_flight_comes_close_enough(mission, name):
    """Compared with the closest distance along the flight."""
    m = mission(name)
    soi = adapter.constants_for(["Mars"])["Mars_SOI"] / adapter.AU
    seen = set()
    for _ in range(20):
        x = random_member(m)
        path = adapter.cartesian_path(adapter.trajectory_points(m, x))[:, :2]
        target = adapter.evaluate(m, x).backward_end
        closest = np.linalg.norm(path - adapter.cartesian_path(target)[0, :2], axis=1).min()
        for limit in (closest * 0.98, closest * 1.02):
            assert adapter.is_flight_feasible(m, x, limit / soi - 1) == (limit > closest)
        seen.add(closest < 1)
    assert True in seen


def test_not_feasible_outside_the_launch_window(mission):
    m = mission("lt_indirect")
    x = random_member(m)
    assert adapter.is_flight_feasible(m, x, 1e4)
    x[0] = m.high[0] + 1
    assert not adapter.is_flight_feasible(m, x, 1e4)
    x[1:4] = 0  # cannot be integrated
    assert not adapter.is_flight_feasible(m, x, 1e4)


def test_basins_of_forward_shooting_improve(mission):
    m = adapter.set_algorithms(mission("lt_indirect"), migrations=0, MBH={"per_feas": [1e4], "N1_Inner": 20})
    result = adapter.run_island(m, "MBH")
    assert result.evaluations > 5 + 5 * 20
    for cost, member in zip(result.costs, result.members, strict=True):
        assert adapter.evaluate(m, member).cost == pytest.approx(cost, rel=1e-12)
