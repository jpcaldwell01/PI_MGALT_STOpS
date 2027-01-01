"""Thrust that depends on the distance from the Sun, and mass flow that follows the thrust."""

import re
from dataclasses import replace

import adapter
import numpy as np
import pytest
from reference_data import OCTAVE
from scipy.integrate import solve_ivp
from test_physics import random_member

SOLAR = ["indirect_2_solar", "direct_2_solar", "lt_indirect_solar", "lt_direct_solar"]
RAUWOLF = adapter.THRUST["Rauwolf-solar"]


def formula(r):
    """As printed in SolarSail_thrust.m."""
    return 1 / r**2 * (1.4279 - (0.6139 / r) + (0.0038 / r**2)) / (1 - 0.2619 * r + 0.0797 * r**2)


# ---- The equations ----------------------------------------------------------------- #


def test_same_thrust_and_mass_flow_as_the_matlab_files():
    """Beyond the distance of the highest power. Closer to the Sun, MATLAB let the thrust fall below zero."""
    radii, expected = OCTAVE["inputs"]["radii"], OCTAVE["outputs"]
    compared = 0
    for radius, thrust, flow in zip(radii, expected["thrust"], expected["mass_flow"], strict=True):
        share = adapter.solar_power(radius)
        if radius > 0.651:
            assert RAUWOLF.full_thrust * share == pytest.approx(thrust, rel=1e-12)
            assert RAUWOLF.full_mass_flow * share == pytest.approx(flow, rel=1e-12)
            compared += 1
        else:
            assert share >= thrust / RAUWOLF.full_thrust
            assert share == adapter.solar_power(0.1)
    assert compared == 6


def test_power_never_falls_towards_the_sun():
    radii = np.linspace(0.05, 40, 20000)
    power = np.array([adapter.solar_power(r) for r in radii])
    assert np.all(np.diff(power) <= 1e-15) and np.all(power > 0)
    assert adapter.solar_power(1) == pytest.approx(1, rel=1e-12)
    assert 1.349 < power[0] < 1.35  # the limit in the formula's MATLAB version
    # Where the formula takes over it has its peak, so the thrust has no kink
    peak = adapter.PEAK_RADIUS
    assert formula(peak) == pytest.approx(power[0], rel=1e-12)
    assert (formula(peak + 1e-4) - formula(peak - 1e-4)) / 2e-4 == pytest.approx(0, abs=1e-5)


def test_mass_flow_is_that_of_the_exhaust():
    """Thrust = mass flow * exhaust speed, and the jet carries all of the power."""
    speed = RAUWOLF.isp * 9.81
    assert RAUWOLF.full_mass_flow * speed == pytest.approx(RAUWOLF.full_thrust, rel=1e-12)
    assert RAUWOLF.full_mass_flow * speed**2 / 2 == pytest.approx(RAUWOLF.power, rel=1e-12)


# ---- Trajectories -------------------------------------------------------------------- #


def thrust_at_1_au(m):
    engine = m.spec["thrust"]
    return 2 * engine["power"] / (9.81 * engine["Isp"])


def rates(m, state, thrust, sine, cosine):
    """Equations of motion written from scratch. ``thrust`` is that at 1 AU [N]. Angle in rad."""
    r, _, u, v, mass = state
    share = formula(max(r, adapter.PEAK_RADIUS))
    acceleration = adapter.force(thrust) * share / mass
    flow = thrust / (9.81 * m.spec["thrust"]["Isp"]) * share * adapter.TU
    mu = adapter.sun_mu(m)
    return [u, v / r, v * v / r - mu / r**2 + acceleration * sine, -u * v / r + acceleration * cosine, -flow]


def fly_segments(m, start, controls, duration):
    """Integrated with SciPy, from the first pair of thrust and angle to the last."""
    state = np.array(start) * [1, np.pi / 180, 1, 1, 1]
    for thrust, angle in controls:
        sine, cosine = np.sin(np.radians(angle)), np.cos(np.radians(angle))
        state = solve_ivp(
            lambda t, y, *control: rates(m, y, *control),
            (0, duration / len(controls)),
            state,
            "DOP853",
            rtol=1e-12,
            atol=1e-12,
            args=(thrust, sine, cosine),
        ).y[:, -1]
    return state * [1, 180 / np.pi, 1, 1, 1]


def test_flight_with_segments_against_scipy(mission):
    m = mission("lt_direct_solar")
    for _ in range(3):
        x = random_member(m)
        x[adapter.switches(m)] = np.round(x[adapter.switches(m)])
        t = adapter.evaluate(m, x)
        controls = [(gene * thrust_at_1_au(m), angle) for gene, angle in x[1:-1].reshape(-1, 2)]
        end = fly_segments(m, t.forward_start[0], controls, x[-1] * 86400 / adapter.TU)
        np.testing.assert_allclose(t.forward_end[0], end, rtol=1e-8, atol=1e-8)


def test_flight_close_to_the_sun_against_scipy(mission):
    """Through the distance where the power reaches its highest value."""
    m = adapter.set_algorithms(mission("lt_direct_solar"))
    x = random_member(m)
    adapter.change_input(m, "thrust.launch_dV_tan", -9)
    x[1:-1:2], x[2:-1:2], x[-1] = 1, 180, 150
    points = adapter.trajectory_points(m, x)
    assert points[:, 0].min() < 0.5 < 0.9 < points[:, 0].max()
    controls = [(thrust_at_1_au(m), 180)] * m.spec["thrust"]["Nseg"]
    end = fly_segments(m, points[0], controls, x[-1] * 86400 / adapter.TU)
    np.testing.assert_allclose(points[-1], end, rtol=1e-7, atol=1e-7)


@pytest.mark.parametrize("name", SOLAR + ["direct_2_flow"])
def test_arcs_have_the_same_mass_where_they_meet(mission, name):
    """MATLAB left open how to find the mass at the arrival."""
    m = mission(name)
    solved = 0
    for _ in range(10):
        t = adapter.evaluate(m, random_member(m))
        if t.forward_end is not None:
            np.testing.assert_allclose(t.forward_end[:, 4], t.backward_end[:, 4], rtol=2e-9)
            np.testing.assert_array_equal(t.forward_start[1:, 4], t.backward_start[:-1, 4])
            solved += 1
    assert solved > 5


def test_mass_flow_follows_a_variable_thrust(mission):
    """The burned mass is the momentum of the engine divided by the exhaust speed."""
    m = mission("direct_2_flow")
    x = random_member(m)
    t = adapter.evaluate(m, x)
    segments = m.spec["thrust"]["Nseg"]
    for leg in range(m.legs):
        first = m.problem.setup.genes.steering[leg]
        thrust = x[first : first + 2 * segments : 2]
        seconds = x[m.tof_index(leg)] * 86400
        burned = thrust.sum() * seconds / segments / (9.81 * m.spec["thrust"]["Isp"])
        assert t.forward_start[leg, 4] - t.backward_start[leg, 4] == pytest.approx(burned, rel=1e-9)


def test_solver_with_flybys_agrees_on_the_first_half(mission):
    m = mission("lt_direct_solar")
    spec = {**m.spec, "solver": adapter.DIRECT}
    spec["thrust"] = {**spec["thrust"], "Nseg": 2 * spec["thrust"]["Nseg"]}
    both = mission(spec)
    x = random_member(both)
    half = np.concatenate((x[: 1 + spec["thrust"]["Nseg"]], [x[-1] / 2]))
    expected = adapter.evaluate(m, half).forward_end
    np.testing.assert_allclose(adapter.evaluate(both, x).forward_end, expected, rtol=1e-9)


def test_velocity_change_before_a_flyby_uses_the_thrust_there(mission):
    solar = mission("direct_2_solar")
    r, v = adapter.body_state(solar, 2459950.0, 1)
    share = adapter.solar_power(np.linalg.norm(r) / adapter.AU)
    assert 0.3 < share < 0.8  # Mars
    out = adapter.flyby_arrival_conditions(solar, 2459950.0, 1, 500, 4000, [0.6, 0])
    change = out["v_spacecraft"] - out["v"]
    expected = 0.6 * thrust_at_1_au(solar) * share * 500 * 86400 / 4000 / 1000  # km/s
    np.testing.assert_allclose(change, [expected, 0, 0], atol=1e-9)


# ---- Options ---------------------------------------------------------------------------- #


@pytest.mark.parametrize(
    "changes, message",
    [
        ({"thrust": 2.0}, "thrust must be None"),
        ({"mass_flow": 2e-5}, "mass_flow must be None"),
        ({"method": "constant"}, "thrust must be None"),
        ({"mass_flow_method": "constant"}, "mass_flow must be None"),
        ({"isp": 0}, "isp of the spacecraft must be a number above 0"),
        ({"power": 0}, "power of the spacecraft must be a number above 0"),
        ({"method": "constant", "thrust": 0}, "needs an engine"),
    ],
)
def test_contradicting_engine_options_are_refused(changes, message):
    with pytest.raises(ValueError, match=message):
        replace(RAUWOLF, **changes)


def test_report_shows_the_solar_engine(mission):
    m = mission("lt_indirect_solar")
    report = adapter.report_of(m, random_member(m))
    line = re.search("Engines: .*", report).group()
    assert line == "Engines: solar electric thrust, 1.0194 N at 1 AU, Isp 3000 s, 3.4637e-05 kg/s at 1 AU"
