"""Missions in files of the user, and what the report says if they do not close."""

import re
from dataclasses import replace

import adapter
import numpy as np
import pytest


@pytest.fixture
def starter(tmp_path, monkeypatch):
    """The file that the command ``new`` writes, in the current folder."""
    monkeypatch.chdir(tmp_path)
    adapter.command_line(["new", "my_mission.py"])
    return tmp_path / "my_mission.py"


def error_of(capsys, *arguments):
    with pytest.raises(SystemExit) as stopped:
        adapter.command_line(arguments)
    assert stopped.value.code == 2
    return capsys.readouterr().err.splitlines()[-1].removeprefix("mgalt-stops: error: ")


def test_new_mission_runs_and_closes(starter, capsys):
    assert "mgalt-stops run my_mission.py\n" in starter.read_text()
    adapter.command_line(["run", "my_mission.py", "--seed", "1", "--no-plots", "--quiet"])
    report = capsys.readouterr().out
    assert "  Closed within the tolerances" in report and "What Could Help" not in report
    gap = re.search(r"Largest gap: ([\d,.]+) km and ([\d,.e-]+) m/s, from Earth to Mars", report)
    assert float(gap[1].replace(",", "")) < 1e5


def test_command_line_changes_an_own_mission(starter, monkeypatch):
    seen = []
    monkeypatch.setattr(adapter.cli, "run_mission", lambda mission, *_, **__: seen.append(mission))
    adapter.command_line(["run", "my_mission.py", "--goal", "propellant", "--serial", "--workers", "3"])
    assert (seen[0].goal, seen[0].parallel, seen[0].workers) == ("propellant", False, 3)


def test_new_never_overwrites(starter, capsys):
    starter.write_text("precious")
    assert "exists already" in error_of(capsys, "new", "my_mission.py")
    assert starter.read_text() == "precious"


def test_new_needs_a_python_file_in_an_existing_folder(starter, capsys):
    assert "must end in .py" in error_of(capsys, "new", "my_mission")
    assert "cannot write" in error_of(capsys, "new", "nowhere/my_mission.py")


@pytest.mark.parametrize(
    "old, new, message",
    [
        ("mass=3000,", "mass=-3000,", r"line \d+: mass of the spacecraft must be a number above 0, not -3000"),
        ("mass=3000,", "mass=3000", r"line 2\d: .*comma"),
        ("solver=DIRECT,", "solver=DIRCT,", r"line \d+: name 'DIRCT' is not defined"),
        ("mission = Mission(", "settings = dict(", "it has no mission"),
    ],
)
def test_mistakes_in_the_file_are_explained(starter, capsys, old, new, message):
    """In one line, with the place in the file instead of a traceback."""
    starter.write_text(starter.read_text().replace(old, new))
    assert re.fullmatch(rf"my_mission\.py(, )?(: )?{message}.*", error_of(capsys, "run", "my_mission.py"))


def test_files_and_missions_that_do_not_exist(starter, capsys):
    assert "'mgalt-stops new other.py' makes one" in error_of(capsys, "run", "other.py")
    assert "'mgalt-stops list' shows all" in error_of(capsys, "run", "other")


def test_mission_is_found_by_its_name_or_if_it_is_the_only_one(starter):
    text = starter.read_text()
    starter.write_text(text.replace("mission = Mission(", "mars = Mission("))
    assert adapter.load_mission(starter).bodies == ("Earth", "Mars")
    starter.write_text(text + "\nother = mission\n")
    assert adapter.load_mission(starter).bodies == ("Earth", "Mars")
    starter.write_text(text.replace("mission = Mission(", "mars = Mission(") + "\nother = mars\n")
    with pytest.raises(ValueError, match="several missions"):
        adapter.load_mission(starter)


def test_starting_the_search_in_the_file_itself_does_not_run_it_twice(starter):
    starter.write_text(starter.read_text() + "\nif __name__ == '__main__':\n    raise RuntimeError\n")
    adapter.load_mission(starter)


@pytest.mark.parametrize(
    "gene, place, hint",
    [
        (-1, 1, "takes the longest time that is allowed"),
        (-1, 0, "takes the shortest time that is allowed"),
        (0, 0, "first days of the launch window. Allow earlier"),
        (0, 1, "last days of the launch window. Allow later"),
        (0, 0.5, None),
    ],
)
def test_report_names_the_limits_that_an_open_trajectory_has_reached(mission, gene, place, hint):
    m = mission("indirect_1")
    member = (m.low + m.high) / 2
    member[gene] = m.low[gene] + place * (m.high[gene] - m.low[gene])
    report = adapter.report_of(m, member)
    assert "NOT CLOSED" in report
    hints = report.partition("What Could Help")[2].partition("\n\n")[0]
    assert "at full thrust all the time" in hints and "another seed" in hints
    assert hint in hints if hint else hints.count("\n- ") == 2


@pytest.mark.parametrize("share, full", [(1.0, True), (0.5, False)])
def test_report_sees_whether_the_engine_has_reserves(mission, share, full):
    m = mission("direct_1")
    member = (m.low + m.high) / 2
    thrust = np.arange(m.problem.space.layout.size)[m.problem.space.layout.steering_genes(0)][::2]
    member[thrust] = share * m.high[thrust]
    assert ("at full thrust all the time" in adapter.report_of(m, member)) == full


def test_gap_in_the_report_is_that_of_the_arcs(mission):
    """Without a weight for the angle, any place on the orbit of the planet will do."""
    m = mission("lt_direct")
    member = (m.low + m.high) / 2
    ends = adapter.evaluate(m, member)
    (r1, a1), (r2, a2) = ends.forward_end[0, :2], ends.backward_end[0, :2]
    distance = np.sqrt(r1**2 + r2**2 - 2 * r1 * r2 * np.cos(np.radians(a1 - a2)))
    assert f"Largest gap: {distance * 1.496e8:,.0f} km" in adapter.report_of(m, member)
    m.config.cost = replace(m.config.cost, angle_weight=0)
    assert f"Largest gap: {abs(r1 - r2) * 1.496e8:,.0f} km" in adapter.report_of(m, member)


def test_names_with_spaces_are_quoted(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    adapter.command_line(["new", "my trip.py"])
    assert capsys.readouterr().out.endswith('mgalt-stops run "my trip.py"\n')
    assert 'mgalt-stops run "my trip.py"\n' in (tmp_path / "my trip.py").read_text()
    assert adapter.load_mission("my trip.py").legs == 1


def test_report_says_if_the_engine_is_too_weak(starter, capsys):
    """Then the limits that the search has run into say nothing. They could even ask for a shorter flight."""
    starter.write_text(starter.read_text().replace("thrust=(0, 0.4)", "thrust=(0, 0.05)"))
    adapter.command_line(["run", "my_mission.py", "--seed", "1", "--no-plots", "--quiet"])
    report = capsys.readouterr().out
    hints = report.partition("What Could Help")[2].partition("\n\n")[0]
    assert "changes by 0.9 km/s" in hints and "needs about 5.6 km/s" in hints and hints.count("\n- ") == 1
    assert "NOT A FLIGHT" in report


@pytest.mark.parametrize("thrust, launch, weak", [(0.25, 0, True), (0.3, 0, False), (0.25, 2, False)])
def test_engine_is_too_weak_only_if_no_flight_is_possible(starter, thrust, launch, weak):
    """700 days to Mars. With 0.3 N it closes."""
    text = starter.read_text().replace("(0, 0.4)", f"(0, {thrust})").replace("[(100, 100)]", "[(100, 200)]")
    starter.write_text(text.replace("isp=3000,", f"isp=3000, launch_dv_tangential={launch},"))
    can, need = adapter.speed_changes(adapter.load_mission(starter))
    assert need == pytest.approx(5.6, abs=0.06) and (can < need) == weak


def test_closed_flight_at_a_limit_could_burn_less_beyond_it(starter, tmp_path, capsys):
    starter.write_text(
        starter.read_text().replace("window_start=datetime(2028, 3, 1)", "window_start=datetime(2028, 9, 1)")
    )
    adapter.command_line(["run", "my_mission.py", "--seed", "1", "--no-plots", "--quiet", "--goal", "propellant"])
    report = capsys.readouterr().out
    assert "  Closed within" in report and "NOT A FLIGHT" not in report
    assert "earlier ones, it may burn less" in report or "longer ones, it may burn less" in report
