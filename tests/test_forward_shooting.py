"""The solvers for a single leg without flybys, which only shoot forward."""

import adapter
import numpy as np
import pytest
from reference_data import OCTAVE
from scipy.integrate import solve_ivp
from test_physics import dead_genes, random_member

LT = ["lt_indirect", "lt_direct", "lt_direct_onoff"]
TRAJECTORIES = list(zip(OCTAVE["inputs"]["trajectories"], OCTAVE["outputs"]["trajectories"], strict=True))


def angle_apart(a, b):
    return (a - b + 180) % 360 - 180


def original(case):
    """A mission with the inputs of a trajectory that the MATLAB files flew."""
    inputs, outputs = case
    if inputs["OPT"]["thrust"]["thrust_method"] == "equation":
        pytest.skip("not ported yet")
    return adapter.octave_mission(inputs), inputs["member"], outputs


@pytest.mark.parametrize("case", TRAJECTORIES)
def test_same_flight_as_the_matlab_files(case):
    m, member, expected = original(case)
    t = adapter.evaluate(m, member)
    np.testing.assert_allclose(t.forward_end[0], expected["end_state"], rtol=1e-9, atol=1e-9)


@pytest.mark.parametrize("case", TRAJECTORIES)
def test_same_cost_as_the_matlab_files(case):
    """With the angle taken the short way around, which the MATLAB files did not do."""
    m, member, expected = original(case)
    t = adapter.evaluate(m, member)
    target, cost = np.array(expected["target"]), m.spec["cost"]
    if cost["Theta"]:
        np.testing.assert_allclose(t.backward_end[0, :4], target, rtol=1e-8, atol=1e-8)
    else:  # MATLAB took a point of the orbit close to the end of the flight
        planet = case[0]["BOD"]
        on_orbit = adapter.orbit_state(planet["R"][0][1], planet["V"][0][1], target[1])
        np.testing.assert_allclose(on_orbit, target, rtol=1e-8)
        gap = t.backward_end[0, :4] - target
        assert abs(gap[1]) < 0.1  # deg
        assert abs(gap[[0, 2, 3]]).max() < 1e-4
    apart = expected["end_state"][1] % 360 - target[1] if cost["Theta"] else 0
    correction = (angle_apart(apart, 0) ** 2 - apart**2) / cost["tolTheta"] ** 2
    relative = 1e-7 if cost["Theta"] else 2e-3
    assert t.cost == pytest.approx(expected["cost"] + correction, rel=relative)
    assert (abs(correction) > 1) == (abs(apart) > 180)


def test_some_reference_trajectories_need_the_short_way_around():
    apart = [
        abs(out["end_state"][1] % 360 - out["target"][1]) for case, out in TRAJECTORIES if case["OPT"]["cost"]["Theta"]
    ]
    assert max(apart) > 180 > min(apart)


# ---- Against an independent formulation ------------------------------------------- #


def cartesian(polar):
    """Position and velocity in the plane [DU, DU/TU] of radius, angle [deg], radial and tangential velocity."""
    out = np.array([np.cos(np.radians(polar[1])), np.sin(np.radians(polar[1]))])
    along = np.array([-out[1], out[0]])
    return polar[0] * out, polar[2] * out + polar[3] * along, out, along


def fly(mu, thrust_direction, thrust, flow, start, extra, extra_rates, duration):
    """Motion in cartesian coordinates with SciPy. ``extra`` are more variables, e.g. the primer vector."""

    def rates(t, y):
        r, v, mass, more = y[:2], y[2:4], y[4], y[5:]
        acceleration = -mu * r / np.linalg.norm(r) ** 3 + thrust / mass * thrust_direction(r, more)
        return np.concatenate((v, acceleration, [-flow], extra_rates(r, more)))

    position, velocity, *_ = cartesian(start)
    y = np.concatenate((position, velocity, start[4:5], extra))
    return solve_ivp(rates, (0, duration), y, "DOP853", rtol=1e-12, atol=1e-12).y[:, -1]


def assert_same_state(t, end):
    position, velocity, *_ = cartesian(t.forward_end[0])
    np.testing.assert_allclose(np.concatenate((position, velocity)), end[:4], rtol=0, atol=1e-7)
    assert t.forward_end[0, 4] == pytest.approx(end[4], rel=1e-9)


def test_indirect_steering_follows_the_primer_vector(mission):
    """Lawden: the thrust points against p, the costate of the velocity, with p'' = G p and the gravity gradient G.

    Independent of the polar equations of the costates. They have no costate of the angle, which sets p'.
    """
    m = mission("lt_indirect")
    mu, engine = adapter.sun_mu(m), m.spec["thrust"]
    for _ in range(3):
        x = random_member(m)
        t = adapter.evaluate(m, x)
        start = t.forward_start[0]
        _, _, out, along = cartesian(start)
        radius, v_rad, v_tan = start[0], start[2], start[3]
        primer = x[1] * out + x[2] * along
        primer_rate = -x[3] * out + (v_rad * x[2] - v_tan * x[1]) / radius * along

        def primer_rates(r, more):
            p, d = more[:2], np.linalg.norm(r)
            return np.concatenate((more[2:], mu * (3 * r * (r @ p) / d**5 - p / d**3)))

        end = fly(
            mu,
            lambda r, more: -more[:2] / np.linalg.norm(more[:2]),
            adapter.force(engine["thrust"]),
            engine["mdot"] * adapter.TU,
            start,
            np.concatenate((primer, primer_rate)),
            primer_rates,
            x[-1] * 86400 / adapter.TU,
        )
        assert_same_state(t, end)


@pytest.mark.parametrize("name", ["lt_direct", "lt_direct_onoff"])
def test_direct_steering_in_cartesian_coordinates(mission, name):
    m = mission(name)
    engine = m.spec["thrust"]
    x = random_member(m)
    x[adapter.switches(m)] = np.round(x[adapter.switches(m)])
    t = adapter.evaluate(m, x)
    state, duration = t.forward_start[0], x[-1] * 86400 / adapter.TU / engine["Nseg"]
    for gene, angle in x[1:-1].reshape(-1, 2):
        newton = gene * engine["thrust"] if name == "lt_direct_onoff" else gene
        sine, cosine = np.sin(np.radians(angle)), np.cos(np.radians(angle))

        def direction(r, more, sine=sine, cosine=cosine):
            out = r / np.linalg.norm(r)
            return sine * out + cosine * np.array([-out[1], out[0]])

        flow = engine["mdot"] * adapter.TU if newton else 0.0
        end = fly(adapter.sun_mu(m), direction, adapter.force(newton), flow, state, [], lambda r, more: [], duration)
        r, v = end[:2], end[2:4]
        d = np.linalg.norm(r)
        state = np.array([d, np.degrees(np.arctan2(r[1], r[0])), r @ v / d, (r[0] * v[1] - r[1] * v[0]) / d, end[4]])
    assert_same_state(t, end)


def test_hamiltonian_is_conserved_without_mass_flow(mission):
    """The equations of the costates belong to those of the motion: their Hamiltonian stays constant."""
    m = adapter.set_algorithms(mission("lt_indirect"))
    adapter.change_input(m, "thrust.mdot", 0)
    mu, thrust = adapter.sun_mu(m), adapter.force(m.spec["thrust"]["thrust"])
    states = adapter.trajectory_points(m, random_member(m))
    l1, l2, l3, radius, _, v_rad, v_tan, mass = states.T
    hamiltonian = (
        l3 * v_rad
        + l1 * (v_tan**2 / radius - mu / radius**2)
        - l2 * v_rad * v_tan / radius
        - np.hypot(l1, l2) * thrust / mass
    )
    assert np.ptp(states[:, 3]) > 0.1
    np.testing.assert_allclose(hamiltonian, hamiltonian[0], rtol=0, atol=1e-9)


# ---- Known answers ------------------------------------------------------------------ #


def coasting(m, days):
    x = random_member(m)
    x[1:-1:2] = 0
    x[-1] = days
    return x


def test_without_thrust_the_flight_is_a_kepler_orbit(mission):
    m = mission("lt_direct")
    for days in (10, 200, 700, 1500):
        t = adapter.evaluate(m, coasting(m, days))
        r, v, *_ = cartesian(t.forward_start[0])
        mu = adapter.sun_mu(m)
        # Kepler's equation
        d, momentum = np.linalg.norm(r), r[0] * v[1] - r[1] * v[0]
        a = 1 / (2 / d - v @ v / mu)
        eccentricity = np.array([v[1] * momentum, -v[0] * momentum]) / mu - r / d
        e = np.linalg.norm(eccentricity)
        start = np.arctan2(r @ v / np.sqrt(mu * a), 1 - d / a)  # eccentric anomaly
        mean = start - e * np.sin(start) + np.sqrt(mu / a**3) * days * 86400 / adapter.TU
        anomaly = mean
        for _ in range(50):
            anomaly -= (anomaly - e * np.sin(anomaly) - mean) / (1 - e * np.cos(anomaly))
        true = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(anomaly / 2), np.sqrt(1 - e) * np.cos(anomaly / 2))
        end = t.forward_end[0]
        assert end[0] == pytest.approx(a * (1 - e * np.cos(anomaly)), rel=1e-9)
        periapsis = np.arctan2(eccentricity[1], eccentricity[0])
        assert angle_apart(end[1], np.degrees(true + periapsis)) == pytest.approx(0, abs=1e-7)
        assert end[0] * end[3] == pytest.approx(momentum, rel=1e-10)
        assert end[4] == m.spec["thrust"]["m0"]


def test_hohmann_transfer(mission):
    """The launch vehicle gives the velocity of the transfer ellipse. After half a revolution without thrust the
    spacecraft is at the other apsis."""
    m = adapter.set_algorithms(mission("lt_direct"))
    x, mu = coasting(m, 1), adapter.sun_mu(m)
    r1, _, v_rad, v_tan, _ = adapter.evaluate(m, x).forward_start[0]
    r2 = 1.523
    a = (r1 + r2) / 2
    to_km_s = adapter.AU / adapter.TU
    adapter.change_input(m, "thrust.launch_dV_rad", -v_rad * to_km_s)
    adapter.change_input(m, "thrust.launch_dV_tan", (np.sqrt(mu * (2 / r1 - 1 / a)) - v_tan) * to_km_s)
    x[-1] = np.pi * np.sqrt(a**3 / mu) * adapter.TU / 86400
    states = adapter.trajectory_points(m, x)
    start, end = states[0], states[-1]
    np.testing.assert_allclose(
        end[:4] - [0, start[1], 0, 0], [r2, 180, 0, np.sqrt(mu * (2 / r2 - 1 / a))], rtol=0, atol=1e-8
    )


# ---- Against forward-backward shooting ------------------------------------------------ #


def test_direct_solvers_agree_on_the_first_half(mission):
    """Forward shooting over half the time with half the segments is the forward arc of the other solver."""
    spec = {**mission("direct_1").spec, "solver": adapter.LT_DIRECT}
    spec["thrust"] = {**spec["thrust"], "Nseg": spec["thrust"]["Nseg"] // 2}
    both, forward = mission("direct_1"), mission(spec)
    x = random_member(both)
    half = np.concatenate((x[: 1 + 2 * spec["thrust"]["Nseg"]], [x[-1] / 2]))
    np.testing.assert_allclose(
        adapter.evaluate(forward, half).forward_end, adapter.evaluate(both, x).forward_end, rtol=1e-9
    )


def test_indirect_solvers_agree_on_the_first_half(mission):
    """As long as no costate leaves the range of -1 to 1, where only one of the solvers limits them."""
    both, forward = mission("indirect_1"), mission("lt_indirect")
    x = random_member(both)
    x[1:4] = [0.01, -0.1, -0.1]
    ours = adapter.evaluate(forward, [*x[:4], x[-1] / 2]).forward_end
    other = adapter.evaluate(both, x).forward_end
    assert abs(adapter.trajectory_points(forward, [*x[:4], x[-1] / 2])[:, :3]).max() < 1
    # The other solver rounds pi to 3.14159 in the angle, 8.4e-7 relative
    ours[0, 1] = ours[0, 1] + (ours[0, 1] - adapter.evaluate(both, x).forward_start[0, 1]) * (np.pi / 3.14159 - 1)
    np.testing.assert_allclose(ours, other, rtol=1e-9)


def test_backward_arc_returns_from_the_end_of_the_forward_flight(mission):
    """So a flight that reaches its target has no cost in either direct solver."""
    both = mission("direct_1")
    forward = mission({**both.spec, "solver": adapter.LT_DIRECT})
    x = random_member(both)
    end = adapter.evaluate(forward, x).forward_end[0]
    np.testing.assert_allclose(adapter.fly_back(both, x, end), adapter.evaluate(both, x).forward_end[0], rtol=1e-8)


# ---- Target ------------------------------------------------------------------------------ #


@pytest.mark.parametrize("name", LT)
def test_target_is_the_planet_at_the_arrival(mission, name):
    m = mission(name)
    x = random_member(m)
    t = adapter.evaluate(m, x)
    planet = adapter.initial_conditions(m, x[0] + x[-1], 1)["polar"]
    np.testing.assert_array_equal(t.backward_end[0, :4], planet)
    np.testing.assert_allclose(t.dates, [[x[0], x[0] + x[-1]]], rtol=0, atol=1e-8)


def on_orbit(mission, name):
    spec = dict(mission(name).spec)
    spec["cost"] = {**spec["cost"], "Theta": 0}
    return mission(spec)


@pytest.mark.parametrize("name", LT)
def test_without_weight_on_the_angle_the_target_is_the_orbit(mission, name):
    m = on_orbit(mission, name)
    x = random_member(m)
    t = adapter.evaluate(m, x)
    assert angle_apart(t.backward_end[0, 1], t.forward_end[0, 1]) == pytest.approx(0, abs=1e-9)
    r, v = adapter.body_state(m, x[0], 1)
    expected = adapter.orbit_state(r, v, t.forward_end[0, 1])
    np.testing.assert_allclose(t.backward_end[0, :4], expected, rtol=1e-12)


@pytest.mark.parametrize("name, body", [("lt_indirect", 0), ("lt_indirect", 1)])
def test_orbit_state_lies_on_the_orbit(mission, name, body):
    """It is where a planet gets to at some time."""
    m = mission(name)
    r, v = adapter.body_state(m, 2459600.0, body)
    for days in (0, 50, 130, 300, 500):
        expected = adapter.polar_state(*adapter.two_body_motion(r, v, days * 86400))
        np.testing.assert_allclose(adapter.orbit_state(r, v, expected[1]), expected, rtol=1e-9, atol=1e-10)
        np.testing.assert_allclose(adapter.orbit_state(r, v, expected[1] + 720), expected, rtol=1e-9, atol=1e-10)


# ---- Bookkeeping --------------------------------------------------------------------------- #


@pytest.mark.parametrize("name", LT)
def test_cost_counts_the_errors_at_the_arrival_and_the_time(mission, name):
    m = mission(name)
    x = random_member(m)
    t = adapter.evaluate(m, x)
    c = m.spec["cost"]
    assert (c["tolR"], c["tolTheta"], c["tolU"], c["tolV"], c["tt"]) == (0.01, 0.1, 0.01, 0.01, 1)
    gap = (t.forward_end - t.backward_end)[0, :4]
    gap[1] = angle_apart(gap[1], 0)
    missed_time = (x[-1] - m.spec["tof"][0]) * 86400 / adapter.TU / m.spec["weighting"]["W_tof_conv"]
    expected = np.sum((gap / [c["tolR"], c["tolTheta"], c["tolU"], c["tolV"]]) ** 2) + missed_time**2
    assert t.cost == pytest.approx(expected, rel=1e-9)
    np.testing.assert_array_equal(t.leg_costs, [t.cost])


@pytest.mark.parametrize("name", LT)
def test_every_gene_counts(mission, name):
    m = mission(name)
    genes = range(len(m.low))
    if name == "lt_direct_onoff":  # an angle means nothing while the engine is off
        genes = [0, 2, len(m.low) - 1]
    assert dead_genes(m, genes) == []


@pytest.mark.parametrize("name", LT)
def test_failed_integration_gives_the_failure_cost(mission, name):
    """The MATLAB files returned a cost that is not a number."""
    m = mission(name)
    x = random_member(m)
    x[1] = np.nan
    cost, legs, leg_costs = adapter.raw_solver_result(m, x)
    assert (cost, legs, *leg_costs) == (adapter.FAILED_COST, (), adapter.FAILED_COST)


def test_costates_of_zero_have_no_direction(mission):
    m = mission("lt_indirect")
    x = random_member(m)
    x[1:4] = 0
    assert adapter.evaluate(m, x).cost == pytest.approx(adapter.FAILED_COST)


@pytest.mark.parametrize("name", LT)
def test_report_and_plots(mission, name):
    m = mission(name)
    x = random_member(m)
    report = adapter.report_of(m, x)
    assert f"Arrival at Mars: {adapter.from_jd(x[0] + x[-1]):%d/%m/%Y}" in report
    mass = adapter.evaluate(m, x).forward_end[0, 4]
    assert f"Mass at End:       {mass:.2f} kg" in report
    points, times = adapter.plotted_flight(m, x)
    end = cartesian(adapter.evaluate(m, x).forward_end[0])[0]
    np.testing.assert_allclose(points[-1], end, atol=1e-6)
    assert max(times) == pytest.approx(x[-1] * 86400 / adapter.TU, rel=1e-9)
