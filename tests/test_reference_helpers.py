"""Deterministic helpers must reproduce the values stored before the refactoring."""

import adapter
import numpy as np
import pytest
from compare import assert_between
from reference_data import HELPERS, current

RTOL = 1e-10  # plain algebra; leaves room for another order of operations


def cases(name, label=lambda c: None):
    found = HELPERS[name]
    return pytest.mark.parametrize(
        "case", found, ids=[f"{i}{'-' + label(c) if label(c) else ''}" for i, c in enumerate(found)]
    )


def close(actual, expected, rtol=RTOL, atol=1e-12):
    np.testing.assert_allclose(actual, expected, rtol=rtol, atol=atol)


def close_dict(actual, expected, **kw):
    assert set(actual) == set(expected)
    for key in expected:
        np.testing.assert_allclose(actual[key], expected[key], rtol=RTOL, atol=kw.get("atol", 1e-9), err_msg=key)


@cases("constants")
def test_constants(case):
    assert (
        adapter.constants_for(case["bodies"])
        == case["expected"] | case["pluto_period_fixed"] | case["soi_radius_fixed"]
    )


@cases("planet_table", lambda c: "-".join(c["bodies"][:2]))
def test_planet_table(case):
    r, v, jd = adapter.planet_table(case["bodies"], case["tspan"])
    assert list(r.shape) == list(v.shape) == case["shape"]
    np.testing.assert_array_equal(jd[case["columns"]], case["jd"])
    # test_planet_data.py compares the vectors of Horizons bit for bit. These here had the Sun subtracted.
    expected = case["sun_centred"]
    close(r[:, case["columns"]], expected["r"], rtol=0, atol=1e-6)
    close(v[:, case["columns"]], expected["v"], rtol=0, atol=1e-12)
    close(r.sum(axis=1), expected["r_sum"], rtol=1e-9, atol=1e-3)
    close(v.sum(axis=1), expected["v_sum"], rtol=1e-9, atol=1e-6)


@cases("variable_limits", lambda c: f"{c['spec']['solver'][6:8]}-{len(c['spec']['bodies']) - 1}")
def test_variable_limits(mission, case):
    limits = adapter.variable_limits(mission(case["spec"]))
    for key, expected in case["expected"].items():
        np.testing.assert_array_equal(limits[key], expected, err_msg=key)


@cases("body_state")
def test_body_state(mission, case):
    """Planet position [km] and velocity [km/s] between ephemeris samples."""
    r, v = adapter.body_state(mission(case["spec"]), case["jd"], case["body"])
    expected = current(case)
    allowance = np.repeat([1e-9 * 1.5e8, 1e-9 * 30], 3)
    assert_between(np.concatenate([r, v]), expected["value"], expected["tight"], allowance, "planet state")


@cases("initial_conditions")
def test_initial_conditions(mission, case):
    close_dict(adapter.initial_conditions(mission(case["spec"]), case["jd"], case["body"]), current(case))


@cases("flyby_arrival_conditions")
def test_flyby_arrival_conditions(mission, case):
    actual = adapter.flyby_arrival_conditions(
        mission(case["spec"]), case["jd"], case["body"], case["tof_days"], case["mass"], case["control"]
    )
    close_dict(actual, current(case))
    assert np.linalg.norm(actual["control"]) <= 1


@cases("gravity_assist")
def test_gravity_assist(mission, case):
    actual = adapter.gravity_assist(
        mission(case["spec"]), *(case[k] for k in ("body", "r", "v", "v_spacecraft", "coefficient"))
    )
    # acos of a number near 1 loses digits, hence 1e-9 km/s.
    close_dict(actual, current(case), atol=1e-9)


@cases("helio_to_lvlh")
def test_helio_to_lvlh(mission, case):
    close_dict(adapter.helio_to_lvlh(mission(case["spec"]), case["r"], case["v"]), case["expected"])


@cases("match_cost", lambda c: f"{len(c['radius'])}legs")
def test_match_cost(mission, case):
    total, legs = adapter.match_cost(
        mission(case["spec"]), *(case[k] for k in ("radius", "angle", "v_rad", "v_tan", "time"))
    )
    expected = current(case)
    close(total, expected["total"])
    close(legs, expected["legs"])


@cases("state_derivative", lambda c: c["spec"]["solver"][6:8])
def test_state_derivative(mission, case):
    """Equations of motion, to full precision. Integration error cannot hide a change here."""
    close(
        adapter.state_derivative(mission(case["spec"]), case["state"], case.get("thrust"), case.get("angle")),
        case["expected"],
        rtol=1e-12,
        atol=1e-15,
    )


@cases("is_feasible", lambda c: c["label"].replace(" ", "_"))
def test_is_feasible(mission, case):
    actual = adapter.is_feasible(
        mission(case["spec"]), *(case[k] for k in ("dates", "forward_end", "backward_end", "tolerance", "percent"))
    )
    assert actual == current(case)


@cases("fix_dates", lambda c: f"{len(c['spec']['bodies']) - 1}legs-{c['label'].replace(' ', '_')}")
def test_fix_dates(mission, case):
    close(adapter.fix_dates(mission(case["spec"]), case["member"]), case["expected"], rtol=1e-14)


def test_option_presets():
    presets, stored = adapter.algorithm_presets(), HELPERS["option_presets"]

    def plain(value):
        if isinstance(value, dict):
            return {k: plain(v) for k, v in value.items() if k != "feas_check"}
        return [plain(v) for v in value] if isinstance(value, (list, tuple)) else value

    # The original kept the confidence of the bees constant, against its own thesis. All else is as it was
    assert {preset.pop("cl_end") for preset in presets["PSO"].values()} == {0.4}
    assert plain(presets) == stored["algorithms"]
    assert {n: plain(adapter.island_options(n)) for n in stored["islands"]} == stored["islands"]
    assert {
        n: plain(adapter.thrust_options(n, [752, 1448], [[100, 100], [300, 300]])) for n in stored["thrust"]
    } == stored["thrust"]
    assert plain(adapter.cost_options(adapter.INDIRECT)) == stored["cost"]
