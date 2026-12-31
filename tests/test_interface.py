"""Progress events, the command line and options without a Python version."""

import logging
import subprocess
import sys

import adapter
import pytest


def test_progress_reports_every_step(mission):
    m = adapter.set_algorithms(mission("indirect_1"), migrations=1, MBH={"feas_tol": 1.0})
    result, events = adapter.run_with_progress(m)
    assert {(e.migration, e.algorithm) for e in events} == {(i, a) for i in (0, 1) for a in ("GA", "DE", "PSO", "MBH")}
    assert {e.phase for e in events if e.algorithm == "MBH"} == {
        "global search",
        "global basins",
        "local search",
        "local basins",
    }
    for migration in (0, 1):
        for island in range(4):
            own = [e for e in events if (e.migration, e.island) == (migration, island)]
            counts = [e.evaluations for e in own]
            assert counts == sorted(counts)
            assert counts[-1] <= result.islands[migration][island].evaluations
            assert all(1 <= e.step <= e.steps and e.best_cost <= e.mean_cost * (1 + 1e-12) for e in own)
    assert min(e.best_cost for e in events) == pytest.approx(result.best.cost, rel=1e-9)


def test_progress_is_logged(mission, caplog):
    m = adapter.set_algorithms(mission("indirect_1"), islands=("GA",), migrations=0)
    with caplog.at_level(logging.INFO):
        adapter.run_logged(m)
    assert sum("generation" in line for line in caplog.messages) == 3


def test_running_does_not_change_the_mission(mission):
    m = adapter.set_algorithms(mission("indirect_1"), islands=("GA", "DE"), migrations=1)
    before = adapter.all_inputs(m)
    adapter.run_with_progress(m)
    assert adapter.all_inputs(m) == before


def test_command_line_works_in_any_directory(tmp_path):
    out = subprocess.run(
        [sys.executable, "-m", "mgalt_stops", "list"],
        cwd=tmp_path,
        env=adapter.command_environment(),
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    assert "demo_short" in out and "demo_long" in out


def test_command_line_runs_a_mission(mission, monkeypatch, capsys, tmp_path):
    m = adapter.set_algorithms(mission("indirect_2"), islands=("GA", "DE"), migrations=0)
    adapter.add_mission(monkeypatch, "tiny", m)
    adapter.command_line(["run", "tiny", "--seed", "1", "--serial", "--save-plots", str(tmp_path / "plots")])
    first = capsys.readouterr().out
    assert {p.name for p in (tmp_path / "plots").iterdir()} == {"trajectory.png", "thrust_angle.png", "leg_costs.png"}
    adapter.command_line(["run", "tiny", "--seed", "1", "--parallel", "--workers", "2", "--no-plots"])
    second = capsys.readouterr().out
    assert "Best Total Cost" in first and "Best Total Cost" in second


def test_command_line_rejects_unknown_missions(capsys):
    with pytest.raises(SystemExit):
        adapter.command_line(["run", "nowhere"])
    assert "demo_short" in capsys.readouterr().err


@pytest.mark.parametrize(
    "name, value",
    [
        ("GA.mate_method", "blending"),
        ("GA.gen_method", "natural_selection"),
        ("GA.gen_method", "thresholding"),
        ("DE.sel_method", "best_so_far"),
        ("DE.F_method", "dither"),
        ("DE.surv_method", "weighted_random"),
        ("thrust.thrust_method", "equation"),
        ("thrust.mdot_method", "equation"),
        ("solver", "LT_DIR_FSM_2D"),
    ],
)
def test_options_that_are_not_ported_say_so(mission, name, value):
    m = adapter.set_algorithms(mission("indirect_2"))
    adapter.change_input(m, name, value)
    with pytest.raises(NotImplementedError, match=value):
        adapter.check_inputs(m)


def test_unknown_methods_are_rejected(mission):
    m = adapter.set_algorithms(mission("indirect_2"))
    adapter.change_input(m, "GA.mate_method", "magic")
    with pytest.raises(ValueError, match="magic"):
        adapter.check_inputs(m)


@pytest.mark.parametrize("name", ["indirect_1", "indirect_2", "direct_1"])
def test_report_shows_departure_and_arrival_dates(mission, name):
    m = mission(name)
    x = (m.low + m.high) / 2
    report = adapter.report_of(m, x)
    departure = x[m.departure_index(m.legs - 1)]
    assert f"Departure from Earth: {adapter.from_jd(x[0]):%d/%m/%Y}" in report
    arrival = adapter.from_jd(departure + x[m.tof_index(m.legs - 1)])
    assert f"Arrival at {m.spec['bodies'][-1]}: {arrival:%d/%m/%Y}" in report
