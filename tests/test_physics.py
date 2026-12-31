"""Checks that need no stored values: conservation laws and solver bookkeeping."""

import adapter
import numpy as np
import pytest

SOLVED = ["indirect_1", "indirect_2", "indirect_5", "direct_1", "direct_2", "direct_5"]


def random_member(m):
    x = m.low + np.random.rand(len(m.low)) * (m.high - m.low)
    for leg in range(1, m.legs):
        x[m.departure_index(leg)] = x[m.departure_index(leg - 1)] + x[m.tof_index(leg - 1)]
    x[adapter.switches(m)] = np.round(x[adapter.switches(m)])
    return x


@pytest.mark.parametrize("name", SOLVED)
def test_leg_costs_sum_to_total(mission, name):
    m = mission(name)
    t = adapter.evaluate(m, random_member(m))
    assert len(t.leg_costs) == m.legs
    assert t.leg_costs.sum() == pytest.approx(t.cost, rel=1e-12)


@pytest.mark.parametrize("name", SOLVED)
def test_cost_is_the_weighted_match_point_error(mission, name):
    """Recompute the cost from the match-point states, independent of the cost function."""
    m = mission(name)
    t = adapter.evaluate(m, random_member(m))
    c = m.spec["cost"]
    gap = t.forward_end - t.backward_end
    around = abs(gap[:, 1]) % 360
    gap[:, 1] = np.minimum(around, 360 - around)
    legs = ((gap[:, :4] / [c["tolR"], c["tolTheta"], c["tolU"], c["tolV"]]) ** 2).sum(axis=1)
    np.testing.assert_allclose(t.leg_costs, legs, rtol=1e-9)


@pytest.mark.parametrize("name", SOLVED)
def test_dates_follow_the_member(mission, name):
    m = mission(name)
    x = random_member(m)
    dates = adapter.evaluate(m, x).dates
    for leg in range(m.legs):
        assert dates[leg, 0] == x[m.departure_index(leg)]
        assert dates[leg, 1] - dates[leg, 0] == pytest.approx(x[m.tof_index(leg)], abs=1e-8)
    np.testing.assert_allclose(dates[:-1, 1], dates[1:, 0], rtol=0, atol=1e-8)


@pytest.mark.parametrize("name", SOLVED)
def test_mass_follows_the_flow_rate(mission, name):
    """Always-on engine: mass at every match point and end is m0 - mdot * time, without jumps."""
    m = mission(name)
    x = random_member(m)
    t = adapter.evaluate(m, x)
    burned = m.spec["thrust"]["mdot"] * 86400 * np.array([x[m.tof_index(leg)] for leg in range(m.legs)])
    start = m.spec["thrust"]["m0"] - np.concatenate([[0], np.cumsum(burned)[:-1]])
    np.testing.assert_allclose(t.forward_start[:, 4], start, rtol=1e-9)
    np.testing.assert_allclose(t.forward_end[:, 4], start - burned / 2, rtol=1e-9)
    np.testing.assert_allclose(t.backward_end[:, 4], start - burned / 2, rtol=1e-9)
    np.testing.assert_allclose(t.backward_start[:, 4], start - burned, rtol=1e-9)


def test_coasting_conserves_energy_and_angular_momentum(mission):
    m = mission("direct_2")
    x = random_member(m)
    for leg in range(m.legs):
        first = m.departure_index(leg) + 1
        x[first : first + 2 * m.spec["thrust"]["Nseg"] : 2] = 0.0
    t = adapter.evaluate(m, x)
    mu = adapter.sun_mu(m)
    for start, end in ((t.forward_start, t.forward_end), (t.backward_start, t.backward_end)):

        def energy(s):
            return (s[:, 2] ** 2 + s[:, 3] ** 2) / 2 - mu / s[:, 0]

        np.testing.assert_allclose(energy(end), energy(start), rtol=1e-6)
        np.testing.assert_allclose(end[:, 0] * end[:, 3], start[:, 0] * start[:, 3], rtol=1e-6)
    assert t.forward_end[0, 4] == m.spec["thrust"]["m0"]  # an engine that is off burns nothing


@pytest.mark.parametrize("name", ["indirect_2", "direct_2"])
def test_flyby_controls_stay_in_the_unit_circle(mission, name):
    m = mission(name)
    x = random_member(m)
    x[m.control_indices(0)] = [0.95, -0.9]
    t = adapter.evaluate(m, x)
    used = t.member[m.control_indices(0)]
    assert np.linalg.norm(used) <= 1
    again = adapter.evaluate(m, t.member)
    assert again.cost == pytest.approx(t.cost, rel=1e-12)


def dead_genes(m, genes):
    x = random_member(m)
    base = adapter.evaluate(m, x).leg_costs
    dead = []
    for g in genes:
        y = x.copy()
        step = 0.01 * (m.high[g] - m.low[g])
        y[g] += step if y[g] < (m.low[g] + m.high[g]) / 2 else -step
        if np.array_equal(adapter.evaluate(m, y).leg_costs, base):
            dead.append(g)
    return dead


@pytest.mark.parametrize(
    "name, genes",
    [
        ("indirect_1", range(8)),
        ("indirect_2", range(19)),
        ("indirect_5", range(11, 22)),
        ("direct_1", range(0, 62, 7)),
        ("direct_2", range(0, 127, 14)),
        ("direct_5", range(65, 130, 13)),
    ],
)
def test_every_gene_affects_the_cost(mission, name, genes):
    assert dead_genes(mission(name), genes) == []


def test_failed_indirect_integration_gives_the_failure_cost(mission):
    m = mission("indirect_2")
    x = random_member(m)
    x[1] = np.nan
    result = adapter.raw_solver_result(m, x)
    assert len(result) == 3
    assert result[0] == adapter.FAILED_COST
    assert np.sum(result[2]) == pytest.approx(adapter.FAILED_COST)


@pytest.mark.parametrize("name", ["direct_1", "direct_2", "direct_5"])
@pytest.mark.parametrize("broken", ["mass", "thrust of the first leg", "thrust of the last leg"])
def test_failed_direct_integration_gives_the_failure_cost(mission, name, broken):
    """A thrust that is not a number spoils the position and velocity, but not the mass."""
    m = adapter.set_algorithms(mission(name))
    x = random_member(m)
    if broken == "mass":
        adapter.change_input(m, "thrust.m0", np.nan)
    else:
        x[m.departure_index(0 if "first" in broken else m.legs - 1) + 1] = np.nan
    result = adapter.raw_solver_result(m, x)
    assert len(result) == 3
    assert result[0] == adapter.FAILED_COST
    assert np.sum(result[2]) == pytest.approx(adapter.FAILED_COST)


def test_flyby_without_velocity_change(mission):
    m = mission("indirect_5")
    for _ in range(20):
        x = random_member(m)
        for flyby in range(m.legs - 1):
            x[m.control_indices(flyby)] = 0.0
        assert np.isfinite(adapter.evaluate(m, x).cost)


def test_planet_position_between_ephemeris_samples(mission):
    """Two-body motion from the nearest sample. Over 2.4 h the series below is good to a centimetre or so."""
    m = mission("indirect_2")
    r, v, jd = adapter.planet_table(m.spec["bodies"], adapter.time_span(m.spec))
    mu, t = adapter.sun_mu_km(m), 8640.0
    for body in range(3):
        for i in (500, 1500, 2500, 3500):
            r0, v0 = r[3 * body : 3 * body + 3, i], v[3 * body : 3 * body + 3, i]
            d = np.linalg.norm(r0)
            acceleration = -mu * r0 / d**3
            jerk = -mu * (v0 / d**3 - 3 * r0 * (r0 @ v0) / d**5)
            expected = r0 + v0 * t + acceleration * t**2 / 2 + jerk * t**3 / 6
            position, _ = adapter.body_state(m, jd[i] + t / 86400, body)
            assert np.abs(position - expected).max() < 0.01  # km


@pytest.mark.parametrize("name", ["direct_1", "direct_2", "direct_5"])
def test_segments_without_thrust_burn_nothing(mission, name):
    """The arrival mass follows from the segments that thrust, in both halves of every leg."""
    m = mission(name)
    x = random_member(m)
    segments = m.spec["thrust"]["Nseg"]
    thrusting = np.random.rand(m.legs, segments) < 0.6
    for leg in range(m.legs):
        first = m.departure_index(leg) + 1
        x[first : first + 2 * segments : 2] *= thrusting[leg]
    t = adapter.evaluate(m, x)
    days = np.array([x[m.tof_index(leg)] for leg in range(m.legs)])
    burned = m.spec["thrust"]["mdot"] * 86400 * days * thrusting.mean(axis=1)
    np.testing.assert_allclose(t.backward_start[:, 4], m.spec["thrust"]["m0"] - np.cumsum(burned), rtol=1e-9)
    np.testing.assert_allclose(t.backward_end[:, 4], t.forward_end[:, 4], rtol=1e-9)


@pytest.mark.parametrize("name", ["indirect_1", "indirect_2", "indirect_5"])
def test_costates_come_from_the_genes_of_their_leg(mission, name):
    m = mission(name)
    x = random_member(m)
    departure, arrival = adapter.start_costates(m, x)
    for leg in range(m.legs):
        first = m.departure_index(leg) + 1
        np.testing.assert_array_equal(departure[leg], x[first : first + 3])
        np.testing.assert_array_equal(arrival[leg], x[first + 3 : first + 6])


@pytest.mark.parametrize(
    "name", ["indirect_2", "indirect_5", "direct_2", "direct_5", "direct_2_onoff", "indirect_2_solar", "direct_2_solar"]
)
def test_velocity_change_before_each_flyby_uses_the_mass_at_the_planet(mission, name):
    """The engine changes the velocity by control * thrust * time / mass. The next leg starts with the same mass."""
    m = mission(name)
    x = random_member(m)
    for flyby in range(m.legs - 1):
        x[m.control_indices(flyby)] = [0.6, -0.5]
    t = adapter.evaluate(m, x)
    for flyby in range(m.legs - 1):
        mass = t.backward_start[flyby, 4]
        assert mass == t.forward_start[flyby + 1, 4]
        assert mass <= t.forward_end[flyby, 4]
        duty_cycle = 1.0  # share of the time with thrust
        if len(adapter.switches(m)):
            first = m.departure_index(flyby) + 1
            duty_cycle = x[first : m.control_indices(flyby)[0] - 1 : 2].mean()
        arrival = adapter.flyby_arrival_conditions(
            m, t.dates[flyby, 1], flyby + 1, x[m.tof_index(flyby)] * duty_cycle, mass, [0.6, -0.5]
        )
        np.testing.assert_allclose(t.backward_start[flyby, 2:4], arrival["polar"][2:], rtol=1e-9)


@pytest.mark.parametrize("name", SOLVED)
@pytest.mark.parametrize(
    "forward, backward, apart",
    [
        (359, 1, 2),
        (1, 359, 2),
        (0.5, 0.25, 0.25),
        (-1, 1, 2),
        (180, 0, 180),
        (0, 180, 180),
        (270, 90, 180),
        (181, 0, 179),
        (0, 179, 179),
        (361, 359, 2),
        (725, 3, 2),
        (-355, 730, 5),
        (720, 0, 0),
    ],
)
def test_angle_errors_go_the_short_way_around(mission, name, forward, backward, apart):
    """User decision: 359 and 1 degrees are 2 degrees apart."""
    m = mission(name)
    same = np.ones((m.legs, 2))
    total, legs = adapter.match_cost(m, same, [[forward, backward]] * m.legs, same, same, same)
    np.testing.assert_allclose(legs, (apart / m.spec["cost"]["tolTheta"]) ** 2, rtol=1e-12)
    assert total == pytest.approx(m.legs * legs[0])


@pytest.mark.parametrize("name", ["indirect_2", "direct_1"])
@pytest.mark.parametrize(
    "radius, forward, backward, tolerance, feasible",
    [
        # At 1 DU, 1 degree is an arc of 0.01745 DU
        (1.0, 100, 101, 0.0175, True),
        (1.0, 100, 101, 0.0174, False),
        (1.0, 101, 100, 0.0174, False),
        # Farther out the same angle is a longer arc
        (5.0, 100, 101, 0.0873, True),
        (5.0, 100, 101, 0.0872, False),
        # The short way around
        (1.0, 359, 1, 0.0350, True),
        (1.0, 359, 1, 0.0348, False),
        (1.0, -1, 1, 0.0350, True),
        (1.0, -1, 1, 0.0348, False),
        (1.0, 0, 0.5, 0.0088, True),
        (1.0, 725, 5, 1e-9, True),
        (1.0, 90, 270, 3.14, False),
    ],
)
def test_arcs_meet_if_their_distance_along_the_orbit_is_small_too(
    mission, name, radius, forward, backward, tolerance, feasible
):
    m = mission(name)
    x = (m.low + m.high) / 2
    dates = adapter.evaluate(m, x).dates
    ends = [[[radius, angle, 0.1, 0.8, 1000]] * m.legs for angle in (forward, backward)]
    assert adapter.is_feasible(m, dates, *ends, tolerance, 1) == [feasible] * m.legs


@pytest.mark.parametrize("name", SOLVED)
def test_members_across_zero_degrees_are_not_punished(mission, name):
    """The angle term of a whole evaluation never exceeds that of half a circle."""
    m = mission(name)
    c = m.spec["cost"]
    for _ in range(5):
        t = adapter.evaluate(m, random_member(m))
        others = (((t.forward_end - t.backward_end)[:, [0, 2, 3]] / [c["tolR"], c["tolU"], c["tolV"]]) ** 2).sum(axis=1)
        assert (t.leg_costs - others <= (180 / c["tolTheta"]) ** 2 * (1 + 1e-9)).all()


@pytest.mark.parametrize("name", SOLVED)
def test_time_term_of_the_cost(mission, name):
    """The squared difference from the wanted time of flight, over the tolerance [TU]."""
    m = mission(name)
    x = random_member(m)
    missed = np.array([x[m.tof_index(leg)] for leg in range(m.legs)]) - m.spec["tof"]
    np.testing.assert_allclose(
        adapter.cost_of_flight_time(m, x, 3.5), (missed * 86400 / adapter.TU / 3.5) ** 2, rtol=1e-6
    )


PLANETS = ("Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune", "Pluto")


def semi_major_axis(body):
    """Average over 1970 to 2030 [km], from the planet table and the vis-viva equation."""
    r, v, _ = adapter.planet_table([body], [2440588.0, 2462867.0])
    return np.mean(1 / (2 / np.linalg.norm(r, axis=0) - (v**2).sum(axis=0) / adapter.constants_for([])["Sun_mu"]))


@pytest.mark.parametrize("body", PLANETS)
def test_orbital_periods_follow_from_the_planet_table(body):
    """Kepler's third law."""
    constants = adapter.constants_for([body])
    period = 2 * np.pi * np.sqrt(semi_major_axis(body) ** 3 / constants["Sun_mu"]) / 86400
    assert constants[f"{body}_per"] == pytest.approx(period, rel=0.01)


@pytest.mark.parametrize("body", PLANETS)
def test_spheres_of_influence_have_the_radius_of_laplace(body):
    """a * (m / M)^(2/5)"""
    constants = adapter.constants_for([body])
    radius = semi_major_axis(body) * (constants[f"{body}_mu"] / constants["Sun_mu"]) ** 0.4
    assert constants[f"{body}_SOI"] == pytest.approx(radius, rel=0.01)


@pytest.mark.parametrize(
    "body, density",
    [
        ("Mercury", 5.43),
        ("Venus", 5.24),
        ("Earth", 5.51),
        ("Mars", 3.93),
        ("Jupiter", 1.33),
        ("Saturn", 0.69),
        ("Uranus", 1.27),
        ("Neptune", 1.64),
        ("Pluto", 1.85),
    ],
)
def test_radius_and_gravity_belong_to_the_same_planet(body, density):
    """The mean density [g/cm^3] is known for each planet."""
    constants = adapter.constants_for([body])
    mass = constants[f"{body}_mu"] / 6.6743e-20  # [kg], with G in km^3/(kg s^2)
    volume = 4 / 3 * np.pi * constants[f"{body}_rad"] ** 3
    assert mass / volume * 1e-12 == pytest.approx(density, rel=0.02)
    assert constants[f"{body}_rad"] < constants[f"{body}_rp"] < constants[f"{body}_SOI"]


@pytest.mark.parametrize("name", ["indirect_5", "direct_2"])
def test_flybys_reach_from_the_lowest_radius_to_the_sphere_of_influence(mission, name):
    m = mission(name)
    r, v = np.array([1.5e8, 0.0, 0.0]), np.array([0.0, 29.0, 0.0])
    for body in range(1, m.legs):
        planet = m.spec["bodies"][body]
        constants = adapter.constants_for([planet])
        for coefficient, expected in ((0.0, constants[f"{planet}_rp"]), (1.0, constants[f"{planet}_SOI"])):
            assert adapter.gravity_assist(m, body, r, v, v * 1.1, coefficient)["periapsis"] == pytest.approx(expected)
