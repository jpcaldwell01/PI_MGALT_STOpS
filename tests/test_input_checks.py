"""Input validation before a run (errorMain)."""

import threading
from dataclasses import replace
from datetime import datetime

import adapter
import numpy as np
import pytest


@pytest.fixture
def valid(mission):
    return adapter.set_algorithms(mission("indirect_2"), migrations=1)


def within(seconds, function, *arguments):
    """The result of the function, or a failure if it takes longer. Works on Windows too, which has no alarm signal."""
    results = []
    thread = threading.Thread(target=lambda: results.append(function(*arguments)), daemon=True)
    thread.start()
    thread.join(seconds)
    assert results, f"no result within {seconds} s"
    return results[0]


def test_valid_inputs_pass_unchanged(valid):
    before = adapter.all_inputs(valid)
    adapter.check_inputs(valid)
    assert adapter.all_inputs(valid) == before


@pytest.mark.parametrize("program, name", [(p, n) for p, names in adapter.preset_names().items() for n in names])
def test_shipped_missions_pass(program, name):
    adapter.check_inputs(adapter.preset_mission(program, name))


def test_number_of_transfers_must_match_the_bodies(valid):
    adapter.change_input(valid, "bodies", ("Earth", "Mars"))
    with pytest.raises(Exception):
        adapter.check_inputs(valid)


@pytest.mark.parametrize("key", ["per_feas", "per_rand"])
def test_mbh_needs_a_percentage_for_each_migration(valid, key):
    adapter.change_input(valid, f"MBH.{key}", [1.0])
    with pytest.raises(Exception):
        adapter.check_inputs(valid)


def test_extra_mbh_percentages_only_warn(valid, caplog):
    adapter.change_input(valid, "MBH.per_feas", [1.0] * 5)
    adapter.check_inputs(valid)
    assert "only uses the first 2" in caplog.text


@pytest.mark.parametrize("key", ["duty_cycle", "n_available"])
@pytest.mark.parametrize("missing", [True, False], ids=["missing", "zero"])
def test_engine_values_are_required(valid, key, missing):
    if missing:
        adapter.change_input(valid, f"thrust.{key}")
    else:
        adapter.change_input(valid, f"thrust.{key}", 0)
    with pytest.raises(Exception):
        adapter.check_inputs(valid)


def test_indirect_solver_rejects_variable_thrust(valid):
    adapter.change_input(valid, "thrust.thrust_method", "variable")
    with pytest.raises(Exception):
        adapter.check_inputs(valid)


@pytest.mark.parametrize("name", ["direct_2", "direct_2_onoff"])
def test_direct_solver_accepts_variable_and_on_off_thrust(mission, name):
    adapter.check_inputs(adapter.set_algorithms(mission(name), migrations=1))


@pytest.mark.parametrize("method, thrust", [("variable", 2.26), ("constant", (0, 2.26))])
def test_thrust_must_fit_the_method(mission, method, thrust):
    m = adapter.set_algorithms(mission("direct_2"), migrations=1)
    adapter.change_input(m, "thrust.thrust_method", method)
    adapter.change_input(m, "thrust.thrust", thrust)
    with pytest.raises(ValueError, match="variable thrust"):
        adapter.check_inputs(m)


@pytest.mark.parametrize("key", ["constraint_Pruning", "best_Leg_Tracking"])
def test_switches_must_be_y_or_n(valid, key):
    adapter.change_input(valid, key, "maybe")
    with pytest.raises(Exception):
        adapter.check_inputs(valid)


def test_mbh_is_moved_behind_the_other_islands(mission):
    """MBH needs the best legs that another island has found."""
    m = adapter.set_algorithms(mission("indirect_2"), islands=("MBH", "GA", "DE"), migrations=1)
    assert adapter.check_inputs(m)["islands"] == ["GA", "DE", "MBH"]


@pytest.mark.parametrize("first", ["MBH", "GA"])
def test_only_mbh_islands_stay_in_place(mission, first):
    islands = [first, "MBH"]
    m = adapter.set_algorithms(mission("indirect_2"), islands=islands, migrations=1)
    assert within(10, adapter.check_inputs, m)["islands"] == islands


def test_islands_keep_their_sharing_options_when_mbh_is_moved(mission):
    connections = ((1, 0, 1), (0, 1, 1), (1, 1, 0))  # (giver, receiver)
    m = adapter.set_algorithms(
        mission("indirect_2"), islands=("MBH", "GA", "DE"), migrations=1, share=(1, 2, 3), connections=connections
    )
    before = adapter.sharing_by_algorithm(m)
    adapter.check_inputs(m)
    assert adapter.sharing_by_algorithm(m) == before
    assert before["share"] == {"MBH": 1, "GA": 2, "DE": 3}


def test_checks_do_not_change_shared_presets(mission):
    """Missions share their options with the presets, which moving MBH must not change."""
    first, second = (adapter.set_algorithms(mission("indirect_2"), islands=("MBH", "GA")) for _ in range(2))
    adapter.share_island_options(first, second)
    adapter.check_inputs(first)
    assert adapter.all_inputs(second).index("'MBH'") < adapter.all_inputs(second).index("'GA'")


def test_leg_tracking_is_switched_off_for_one_transfer(mission):
    m = adapter.set_algorithms(mission("indirect_1"), leg_tracking=True, migrations=1)
    assert not adapter.check_inputs(m)["leg_tracking"]


@pytest.mark.parametrize("name", ["GA", "DE", "PSO", "MBH"])
def test_island_without_parameters_is_rejected(valid, name):
    adapter.change_input(valid, name)
    with pytest.raises(ValueError, match=name):
        adapter.check_inputs(valid)


@pytest.mark.parametrize("key", ["rep_opt", "sel_opt"])
def test_sharing_options_are_needed_for_each_island(valid, key):
    adapter.change_sharing(valid, key, [3, 3])
    with pytest.raises(ValueError, match="each of the 4 islands"):
        adapter.check_inputs(valid)


@pytest.mark.parametrize(
    "name, changes",
    [("GA", {"Npop": 5, "elite": 5}), ("DE", {"Npop": 3}), ("PSO", {"Npop": 1}), ("PSO", {"K": 0})],
)
def test_populations_that_cannot_work_are_rejected(mission, name, changes):
    """DE with three members searched for a fourth one forever."""
    with pytest.raises(ValueError, match=name):
        adapter.set_algorithms(mission("indirect_2"), **{name: changes})


def test_forced_revolutions_are_rejected(valid):
    adapter.change_input(valid, "thrust.orbit_check", "on")
    with pytest.raises(NotImplementedError, match="revolutions"):
        adapter.check_inputs(valid)


def test_launch_window_must_not_end_before_it_starts(valid):
    adapter.change_input(valid, "window1", datetime(2022, 12, 1))
    adapter.change_input(valid, "window2", datetime(2020, 11, 1))
    with pytest.raises(ValueError, match="window"):
        adapter.check_inputs(valid)


def test_time_of_flight_must_stay_positive(valid):
    adapter.change_input(valid, "margin", [(752, 100), (300, 300)])
    with pytest.raises(ValueError, match="time of flight"):
        adapter.check_inputs(valid)


@pytest.mark.parametrize(
    "ephemeris, window, message",
    [
        ("JPL_Horizons", (1969, 1970), "begin on 1 Jan 1970"),
        ("JPL_Horizons", (2025, 2026), "end on 31 Dec 2030"),
        ("auto", (1849, 1850), "1850 to 2149"),
        ("auto", (2144, 2145), "1850 to 2149"),
    ],
)
def test_missions_without_planet_data_are_rejected(valid, ephemeris, window, message):
    config = valid.config
    dates = {"window_start": datetime(window[0], 12, 1), "window_end": datetime(window[1], 2, 1)}
    with pytest.raises(ValueError, match=message):
        replace(config, ephemeris=ephemeris, **dates)


def test_ephemeris_and_its_file_must_match(valid, tmp_path):
    adapter.change_input(valid, "ephemeris", "jplEphem")
    with pytest.raises(ValueError, match="ephemeris_file must be given"):
        adapter.check_inputs(valid)
    adapter.change_input(valid, "ephemeris_file", tmp_path / "nothing.bsp")
    with pytest.raises(ValueError, match="no ephemeris file"):
        adapter.check_inputs(valid)
    adapter.change_input(valid, "ephemeris", "magic")
    with pytest.raises(ValueError, match="magic"):
        adapter.check_inputs(valid)


def test_duty_cycle_is_only_required_for_mgalt_solvers(mission):
    """The solvers without flybys have no use for it."""
    m = adapter.set_algorithms(mission("indirect_1"), migrations=1)
    adapter.change_input(m, "solver", "LT_IN_FSM_2D")
    adapter.change_input(m, "thrust.duty_cycle")
    adapter.check_inputs(m)


def test_solvers_without_flybys_need_a_single_leg(valid):
    adapter.change_input(valid, "solver", "LT_IN_FSM_2D")
    with pytest.raises(ValueError, match="cannot fly by"):
        adapter.check_inputs(valid)


@pytest.mark.parametrize(
    "option, value",
    [("global_members", 0), ("local_tries", 2.5), ("feasibility_percent", (5, -1)), ("feasibility_tolerance", -1e-5)],
)
def test_impossible_options_of_mbh_are_rejected(valid, option, value):
    with pytest.raises(ValueError, match=f"{option} of MBH"):
        replace(valid.config.mbh, **{option: value})
    setattr(valid.config.mbh, option, value)
    with pytest.raises(ValueError, match=f"{option} of MBH"):
        adapter.check_inputs(valid)


WRONG = [
    ("thrust", "mass", (-5.0, 0, float("nan"), float("inf"), None, "heavy")),
    ("thrust", "thrust", (-2, float("nan"))),
    ("thrust", "mass_flow", (-1e-5, float("nan"))),
    ("thrust", "isp", (-1, 0)),
    ("thrust", "duty_cycle", (5, -1, 0, None)),
    ("thrust", "engines", (-3, 0, 1.5, None)),
    ("thrust", "segments", (0, -2, 7.5)),
    ("thrust", "launch_dv_tangential", (float("nan"), None)),
    ("cost", "radius_tolerance", (0, -1, float("nan"))),
    ("cost", "time_tolerance", (0,)),
    ("cost", "radius_weight", (-1, float("nan"))),
    ("cost", "control_step", (0, -0.1)),
    ("islands", "migrations", (-1, 1.5)),
    ("islands", "algorithms", ([],)),
    ("islands", "share", ((-1, 3, 3, 3), (float("nan"), 3, 3, 3))),
    ("ga", "generations", (0, 2.5)),
    ("ga", "population", (1,)),
    ("ga", "crossover_probability", (7, -0.1)),
    ("ga", "elite", (-1,)),
    ("de", "population", (3,)),
    ("de", "generations", (0,)),
    ("de", "scale", ((0.9, 0.5), (0.5,), (0.5, float("nan")))),
    ("de", "tournament_size", (0, 1000)),
    ("pso", "steps", (0,)),
    ("pso", "max_velocity", (-1, 0)),
    ("pso", "own_confidence", (1.5,)),
]


@pytest.mark.parametrize("part, option, value", [(part, name, v) for part, name, values in WRONG for v in values])
def test_impossible_values_are_rejected(valid, part, option, value):
    """Some of these once gave trajectories that counted as closed. Also if they are set later."""
    options = getattr(valid.config, part)
    with pytest.raises(ValueError):
        replace(valid.config, **{part: replace(options, **{option: value})})
    setattr(options, option, value)
    with pytest.raises(ValueError):
        adapter.check_inputs(valid)


@pytest.mark.parametrize(
    "option, value, message",
    [
        ("workers", 0, "workers"),
        ("workers", 2.5, "workers"),
        ("time_margins", [(-5, 5), (5, 5)], "time margin"),
        ("time_margins", [(5,), (5, 5)], "days less and more"),
        ("times_of_flight", [float("nan"), 500], "time of flight"),
        ("window_start", "2020-01-01", "must be a datetime"),
        ("bodies", ("Earth",), "departure and an arrival"),
        ("bodies", "Earth", "departure and an arrival"),
    ],
)
def test_impossible_missions_are_rejected(valid, option, value, message):
    with pytest.raises(ValueError, match=message):
        replace(valid.config, **{option: value})


def test_numbers_of_numpy_are_numbers(valid):
    thrust = replace(valid.config.thrust, mass=np.float32(5000), engines=np.int64(2), isp=np.float64(3000))
    replace(valid.config, thrust=thrust, workers=np.int64(3))


def test_every_trajectory_would_close_without_weights(valid):
    gaps = {f"{name}_weight": 0 for name in ("radius", "angle", "radial_velocity", "tangential_velocity")}
    with pytest.raises(ValueError, match="at least one gap"):
        replace(valid.config.cost, **gaps, time_weight=1)
    replace(valid.config.cost, **{**gaps, "radius_weight": 1})


def test_segments_must_be_even_with_flybys_before_the_run_starts(mission):
    config = mission("direct_2").config
    with pytest.raises(ValueError, match="even number of segments"):
        replace(config, thrust=replace(config.thrust, segments=7))


def test_default_tolerances_follow_the_solver(valid):
    """A copy of a mission with another solver gets the tolerances of that solver, unless the user has chosen some."""
    flybys = replace(valid.config, bodies=("Earth", "Mars"), times_of_flight=[700], time_margins=[(50, 50)], cost=None)
    forward = replace(flybys, solver="LT_IN_FSM_2D")
    assert (flybys.cost.radius_tolerance, forward.cost.radius_tolerance) == (0.001, 0.01)
    assert replace(forward, solver=flybys.solver).cost == flybys.cost
    chosen = replace(flybys, cost=replace(flybys.cost, radius_tolerance=0.002))
    assert replace(chosen, solver="LT_IN_FSM_2D").cost.radius_tolerance == 0.002
