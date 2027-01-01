"""The compiled core: accuracy against SciPy, the same results as plain Python, and its cache on disk."""

import json
import os
import subprocess
import sys
import threading

import adapter
import numpy as np
import pytest
from missions import SPECS
from scipy.integrate import solve_ivp
from test_physics import SOLVED, random_member

ALL = SOLVED + [
    "direct_2_onoff",
    "lt_indirect",
    "lt_direct",
    "lt_direct_onoff",
    "indirect_2_solar",
    "direct_2_solar",
    "lt_indirect_solar",
]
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


@pytest.mark.parametrize("name", ALL)
def test_arcs_agree_with_scipy(mission, name):
    m = mission(name)
    for _ in range(2):
        for arc in adapter.arcs(m, random_member(m)):
            exact = exact_states(arc, None)[-1]
            for end in (arc.points[-1, -5:], arc.match):
                if end is not None:
                    np.testing.assert_allclose((end - exact) / STATE_SCALE, 0, atol=1e-7)


# Members of an optimization in which a costate passes its limit for only part of an integration step.
# Before steps ended at the limits, the error estimate missed that, and the costs were off by up to 2e-05.
# fmt: off
TOUCHING = [
    [2459183.050531621, -0.12329439767980609, 0.9726985833908581, 0.44047200452652246, -0.6274000938875071,
     0.9992532254505615, 0.3644730684750603, 0.0, 0.8679364343857489, -0.3676083477782484, 769.5373964037102,
     2459952.5879280246, 0.8727539443012634, 0.936076967520892, -0.996728026451733, -0.47381556805474423,
     -0.9989223745575362, 0.5204416969299164, 1629.4627261387645],
    [2459168.8777890215, -0.12386331124408795, 0.9732929706523691, 0.43084197497942206, -0.5966905788119146, 1.0,
     0.3877923318342944, 0.25586013598856955, 0.8149656928736796, -0.4295935614208388, 760.9737502551408,
     2459929.8515392765, 0.9420635805984139, 0.9850566438346521, -0.9981520368620771, -0.13268204361878433,
     -0.9768337852249844, 0.7126566652401093, 1646.6744519392792],
    [2459154.5, -0.14, 1.0, 0.4600000000000001, -0.6759999999999999, 1.0, 0.3770000000000001, 0.602,
     0.7460000000000001, -0.492, 751.9530000000001, 2459906.453, 1.0, 0.8043390306329006, -0.3619758391121182,
     -1.0, -0.8733218571237455, 1.0, 1614.4899388478161],
    [2459170.623560647, -0.4121449599127641, 0.8488671380512489, 0.12270023954562667, -0.8331097999090016,
     0.63953771269164, 0.13811454143824356, 0.5258724884886192, 0.8422346143630438, -0.5670710638710315,
     785.0868140339081, 2459955.710374681, 0.6160091214456926, 0.9988540278145079, -0.9506843999834783,
     -0.2918814993533939, -0.7617824500970184, 0.8995864187666949, 1686.4174235622688],
]
# fmt: on


@pytest.mark.parametrize("member", TOUCHING)
def test_costates_that_barely_pass_their_limit(mission, member):
    m = mission("indirect_2")
    for arc in adapter.arcs(m, member):
        gap = arc.match - exact_states(arc, None)[-1]
        np.testing.assert_allclose(gap / STATE_SCALE, 0, atol=1e-8)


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


@pytest.mark.parametrize("name", ALL)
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


@pytest.mark.parametrize(
    "name",
    [
        "indirect_1",
        "indirect_2",
        "direct_1",
        "direct_2",
        "direct_2_onoff",
        "lt_indirect",
        "lt_direct",
        "direct_2_solar",
    ],
)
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
    for name in ALL:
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


def test_results_come_as_they_are_finished():
    """The first item waits until the last one has arrived."""
    arrived = threading.Event()

    def work(item):
        assert item != 0 or arrived.wait(10)
        return item * 10

    results = []
    for result in adapter.as_finished(work, range(3), 2):
        results.append(result)
        if result == (2, 20):
            arrived.set()
    assert results == [(1, 10), (2, 20), (0, 0)]
    assert list(adapter.as_finished(work, range(1, 3), 1)) == [(0, 10), (1, 20)]
