"""Input validation before a run (errorMain)."""

import contextlib
import signal
from datetime import datetime

import adapter
import pytest


@pytest.fixture
def valid(mission):
    return adapter.set_algorithms(mission("indirect_2"), migrations=1)


@contextlib.contextmanager
def time_limit(seconds):
    def stop(*_):
        raise TimeoutError(f"still running after {seconds} s")

    old = signal.signal(signal.SIGALRM, stop)
    signal.alarm(seconds)
    try:
        yield
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, old)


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


def test_direct_solver_accepts_variable_thrust(mission):
    adapter.check_inputs(adapter.set_algorithms(mission("direct_2"), migrations=1))


@pytest.mark.parametrize(
    "window",
    [(datetime(1969, 12, 31), datetime(1970, 6, 1)), (datetime(2025, 1, 1), datetime(2025, 3, 1))],
    ids=["before_1970", "after_2030"],
)
def test_dates_outside_the_ephemeris_are_rejected(valid, window):
    adapter.change_input(valid, "window1", window[0])
    adapter.change_input(valid, "window2", window[1])  # 2025 + 2600 days of flight ends in 2032
    with pytest.raises(Exception):
        adapter.check_inputs(valid)


@pytest.mark.parametrize("key", ["constraint_Pruning", "best_Leg_Tracking"])
def test_switches_must_be_y_or_n(valid, key):
    adapter.change_input(valid, key, "maybe")
    with pytest.raises(Exception):
        adapter.check_inputs(valid)


def test_mbh_is_moved_behind_the_other_islands(mission):
    """MBH needs the best legs that another island has found."""
    m = adapter.set_algorithms(mission("indirect_2"), islands=("MBH", "GA", "DE"), migrations=1)
    assert adapter.check_inputs(m)["islands"] == ["GA", "DE", "MBH"]


# ---- Known bugs: these describe the correct behavior ------------------------------- #


@pytest.mark.xfail(strict=True, reason="errorMain.py:261 compares (==) instead of assigning (roadmap)")
def test_leg_tracking_is_switched_off_for_one_transfer(mission):
    m = adapter.set_algorithms(mission("indirect_1"), leg_tracking=True, migrations=1)
    assert not adapter.check_inputs(m)["leg_tracking"]


@pytest.mark.xfail(strict=True, reason="errorMain.py:105: `solver == A or 'B'` is always true (roadmap)")
def test_duty_cycle_is_only_required_for_mgalt_solvers(mission):
    m = adapter.set_algorithms(mission("indirect_1"), migrations=1)
    adapter.change_input(m, "solver", "LT_IN_FSM_2D")
    adapter.change_input(m, "thrust.duty_cycle")
    adapter.check_inputs(m)


@pytest.mark.xfail(
    strict=True, reason="errorMain.py:192-243: hasattr(GR[i1], 'GA') asks a string, so the checks never run (roadmap)"
)
@pytest.mark.parametrize("name", ["GA", "DE", "PSO"])
def test_island_without_parameters_is_rejected(valid, name):
    adapter.change_input(valid, name)
    with pytest.raises(Exception):
        adapter.check_inputs(valid)


@pytest.mark.xfail(
    strict=True, reason="errorMain.py:88-101 raises inside its own try block, so forced revolutions only warn"
)
def test_forced_revolutions_are_rejected(valid):
    adapter.change_input(valid, "thrust.orbit_check", "on")
    with pytest.raises(Exception):
        adapter.check_inputs(valid)


@pytest.mark.xfail(
    strict=True, reason="errorMain.py:155 compares the window start with the latest arrival, not the window end"
)
def test_launch_window_must_not_end_before_it_starts(valid):
    adapter.change_input(valid, "window1", datetime(2022, 12, 1))
    adapter.change_input(valid, "window2", datetime(2020, 11, 1))
    with pytest.raises(Exception):
        adapter.check_inputs(valid)


@pytest.mark.xfail(strict=True, reason="errorMain.py:272-274 announces a change to 'JPL_Horizons' but does not make it")
def test_unsupported_ephemeris_is_replaced(valid):
    adapter.change_input(valid, "ephemeris", "jplEphem")
    assert adapter.check_inputs(valid)["ephemeris"] == "JPL_Horizons"


@pytest.mark.xfail(strict=True, raises=TimeoutError, reason="errorMain.py:267 loops forever when every island is MBH")
def test_only_mbh_islands(mission):
    m = adapter.set_algorithms(mission("indirect_2"), islands=("MBH",), migrations=1)
    with time_limit(2):
        adapter.check_inputs(m)
