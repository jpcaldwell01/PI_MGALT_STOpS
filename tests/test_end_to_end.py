"""Complete tiny runs through the real entry points, without a display."""

import adapter
import numpy as np
import pytest


@pytest.mark.parametrize(
    "program, name, parallel",
    [
        ("main", "indirect_2", False),
        pytest.param("demo", "indirect_2", True, marks=pytest.mark.slow),
        pytest.param("main", "direct_2", False, marks=pytest.mark.slow),
        ("main", "direct_2_onoff", False),
        ("main", "indirect_2_sides", True),
        ("main", "lt_indirect", True),
        ("main", "lt_direct_onoff", False),
    ],
)
def test_complete_run(mission, monkeypatch, capsys, program, name, parallel):
    m = adapter.set_algorithms(
        mission(name),
        parallel=parallel,
        islands=("DE", "GA", "PSO", "MBH"),
        migrations=1,
        MBH={"feas_tol": 1.0, "N1_Outer": 4, "N2_Outer": 1},
    )
    adapter.change_input(m, "cluster_Pruning", "y")

    best = adapter.run_program(program, m, monkeypatch)

    assert best.shape == m.low.shape
    assert (best >= m.low - 1e-6).all() and (best <= m.high + 1e-6).all()
    printed = capsys.readouterr().out
    assert "Optimization Complete" in printed
    cost = float(printed.split("Best Total Cost:")[1].split()[0])
    assert adapter.evaluate(m, best).cost == pytest.approx(cost, rel=1e-6, abs=0.01)


@pytest.mark.slow
def test_complete_run_with_one_transfer(mission, monkeypatch, capsys):
    m = adapter.set_algorithms(mission("indirect_1"), islands=("DE", "GA", "PSO", "MBH"), migrations=1)
    best = adapter.run_program("main", m, monkeypatch)
    assert np.isfinite(best).all()
    assert "Optimization Complete" in capsys.readouterr().out


def test_run_with_the_other_islands(mission, monkeypatch, capsys):
    """The plot of the leg costs has a color for each of them."""
    m = adapter.set_algorithms(mission("indirect_2"), islands=("LM", "SURROGATE", "GENERATIVE"))
    adapter.run_program("main", m, monkeypatch)
    assert "Optimization Complete" in capsys.readouterr().out


@pytest.mark.slow
@pytest.mark.parametrize("name", ["custom", "demo_short", "MGALT_STOpS_T2_DIR_SHORT"])
def test_shipped_missions_find_closed_trajectories(name):
    """The point of the missions. A cost of at most 1 means that all gaps are within their tolerances."""
    best = adapter.run_logged(adapter.preset_mission("main", name)).best
    assert best.cost <= 1
