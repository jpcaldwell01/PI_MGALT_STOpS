"""The compiled core: accuracy against SciPy, the same results as plain Python, and its cache on disk."""

import json
import os
import subprocess
import sys

import adapter
import numpy as np
import pytest
from missions import SPECS
from scipy.integrate import solve_ivp
from test_physics import SOLVED, random_member

STATE_SCALE = np.array([1.0, 360.0, 1.0, 1.0, 20000.0])  # DU, deg, DU/TU, DU/TU, kg


def exact_states(arc, times):
    """The same equations with SciPy at a much tighter tolerance."""
    solution = solve_ivp(
        lambda t, state: arc.rates(state),
        (0, arc.duration),
        arc.points[0],
        "DOP853",
        times,
        rtol=1e-13,
        atol=1e-13,
    )
    return solution.y[-5:].T


@pytest.mark.parametrize("name", SOLVED)
def test_arcs_agree_with_scipy(mission, name):
    m = mission(name)
    for _ in range(2):
        for arc in adapter.arcs(m, random_member(m)):
            gap = arc.points[-1, -5:] - exact_states(arc, None)[-1]
            np.testing.assert_allclose(gap / STATE_SCALE, 0, atol=1e-7)


@pytest.mark.parametrize("name", ["indirect_2", "direct_2"])
def test_points_for_plots(mission, name):
    """They lie on the exact solution, and the last one is the match point of the evaluation."""
    m = mission(name)
    matches = 0
    for arc in adapter.arcs(m, random_member(m)):
        times = np.linspace(0, arc.duration, len(arc.points))
        gaps = arc.points[:, -5:] - exact_states(arc, times)
        np.testing.assert_allclose(gaps / STATE_SCALE, 0, atol=1e-7)
        if arc.match is not None:
            matches += 1
            np.testing.assert_allclose((arc.points[-1, -5:] - arc.match) / STATE_SCALE, 0, atol=1e-7)
    assert matches == 2 * m.legs


@pytest.mark.parametrize("name", SOLVED)
def test_threads_do_not_change_the_result(mission, name):
    m = mission(name)
    members = [random_member(m) for _ in range(30)]
    members[7][3] = np.nan  # a failed member must not disturb the others
    serial = adapter.evaluate_population(m, members, 1)
    parallel = adapter.evaluate_population(m, members, 3)
    alone = [adapter.evaluate(m, member) for member in members]
    for one, other in zip(serial, parallel, strict=True):
        np.testing.assert_array_equal(one, other)
    np.testing.assert_array_equal(serial[0], [t.cost for t in alone])
    assert serial[0][7] == adapter.FAILED_COST and (np.delete(serial[0], 7) < adapter.FAILED_COST).all()


PLAIN_PYTHON = """
import json, sys, adapter, numba
assert numba.config.DISABLE_JIT
spec, members = json.load(sys.stdin)
mission = adapter.build_mission(spec)
results = [adapter.evaluate(mission, member) for member in members]
print(json.dumps([[r.cost, r.forward_end.tolist(), r.backward_end.tolist(), r.member.tolist()] for r in results]))
"""


@pytest.mark.parametrize("name", ["indirect_1", "indirect_2", "direct_1", "direct_2", "direct_2_onoff"])
def test_plain_python_gives_the_same_result(mission, name):
    """The compiled functions, run by the Python interpreter instead.

    Rounding errors can change the size of a step, so the results differ by as much as the integration error.
    """
    m = mission(name)
    members = [random_member(m) for _ in range(2)]
    done = subprocess.run(
        [sys.executable, "-c", PLAIN_PYTHON],
        input=json.dumps([SPECS[name], [member.tolist() for member in members]]),
        env={**adapter.command_environment(tests=True), "NUMBA_DISABLE_JIT": "1"},
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr
    for member, (cost, forward_end, backward_end, used) in zip(members, json.loads(done.stdout), strict=True):
        t = adapter.evaluate(m, member)
        assert t.cost == pytest.approx(cost, rel=1e-7)
        np.testing.assert_allclose((t.forward_end - forward_end) / STATE_SCALE, 0, atol=1e-8)
        np.testing.assert_allclose((t.backward_end - backward_end) / STATE_SCALE, 0, atol=1e-8)
        np.testing.assert_array_equal(t.member, used)


def test_every_mission_uses_the_same_compiled_solver(mission):
    """Other types in the solver input, such as an int for a float, would cost half a minute of compiling."""
    for name in SOLVED + ["direct_2_onoff"]:
        m = adapter.set_algorithms(mission(name))
        adapter.change_input(m, "thrust.m0", 15000)
        adapter.raw_solver_result(m, random_member(m))
        assert adapter.solver_versions(m) == 1


def run_compiled_force(folder, **environment):
    done = subprocess.run(
        [sys.executable, "-c", adapter.COMPILED_FORCE],
        env={**os.environ, "PYTHONPATH": str(folder), **environment},
        cwd=folder,
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr
    return float(done.stdout), done.stderr


def test_compiled_code_on_disk_follows_changes_in_other_files(tmp_path):
    """Numba itself only looks at the file of the function, so it would go on with the old constant."""
    constants = adapter.copy_compiled_code(tmp_path)
    before, _ = run_compiled_force(tmp_path)
    assert list(tmp_path.glob("mgalt_stops/solvers/__pycache__/*.nbc"))
    text = constants.read_text()
    assert "AU = 1.496e8" in text
    constants.write_text(text.replace("AU = 1.496e8", "AU = 2.992e8"))
    after, _ = run_compiled_force(tmp_path)
    assert after == pytest.approx(before / 2, rel=1e-12)


def test_works_without_a_folder_for_compiled_code(tmp_path):
    """As with a read-only installation and home folder. One warning, not one for each function."""
    adapter.copy_compiled_code(tmp_path)
    # This locator only accepts packages inside a zip file, so none is left for normal files
    force, messages = run_compiled_force(tmp_path, NUMBA_CACHE_LOCATOR_CLASSES="ZipCacheLocator")
    assert force == pytest.approx(run_compiled_force(tmp_path)[0], rel=1e-12)
    assert messages.count("Every run has to compile the solvers again") == 1
