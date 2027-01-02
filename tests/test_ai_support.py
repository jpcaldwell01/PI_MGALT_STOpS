"""The result as JSON, and the instructions for AI assistants: every command, name and number in them must be right."""

import json
import math
import re
import shlex

import adapter
import pytest

SKILL = adapter.REPO_ROOT / ".claude/skills/plan-trajectory/SKILL.md"
GUIDES = [SKILL, adapter.REPO_ROOT / "AGENTS.md"]

ORBITS = {  # mean distances from the Sun [AU]
    "Mercury": 0.3871,
    "Venus": 0.7233,
    "Mars": 1.5237,
    "Jupiter": 5.203,
    "Saturn": 9.537,
    "Uranus": 19.19,
    "Neptune": 30.07,
}
EARTH_SPEED = 29.785  # km/s


def run_to_json(tmp_path, *arguments):
    adapter.command_line(
        ["run", *arguments, "--seed", "1", "--no-plots", "--quiet", "--json", str(tmp_path / "r.json")]
    )
    return json.loads((tmp_path / "r.json").read_text())


@pytest.fixture
def mission_file(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    adapter.command_line(["new", "my_mission.py"])
    return tmp_path / "my_mission.py"


# ---- Result as JSON ------------------------------------------------------------------------ #


def test_json_has_the_numbers_of_a_closed_flight(tmp_path, capsys):
    result = run_to_json(tmp_path, "demo_short")
    report = capsys.readouterr().out
    assert result["closed"] is True and result["what_could_help"] == [] and result["seed"] == 1
    assert "Closed within the tolerances" in report and f"{result['propellant_percent']:.2f} percent" in report
    first, second = result["legs"]
    assert [first["from"], first["to"], second["to"]] == result["mission"]["bodies"]
    assert first["arrival"] == second["departure"] == result["flybys"][0]["date"]
    assert first["days"] + second["days"] == pytest.approx(result["flight_time_days"])
    burned = first["mass_at_start_kg"] - second["mass_at_end_kg"]
    assert burned == pytest.approx(result["propellant_kg"], rel=1e-6)
    assert result["propellant_percent"] == pytest.approx(100 * burned / result["mission"]["launch_mass_kg"])
    assert result["flybys"][0]["body"] == "Mars" and result["flybys"][0]["periapsis_height_km"] > 0


def test_json_of_an_open_trajectory_says_what_could_help(tmp_path, mission_file, capsys):
    mission_file.write_text(mission_file.read_text().replace("thrust=(0, 0.4)", "thrust=(0, 0.05)"))
    result = run_to_json(tmp_path, "my_mission.py")
    assert result["closed"] is False and "engine is too weak" in result["what_could_help"][0]
    report = capsys.readouterr().out
    assert all(hint in report for hint in result["what_could_help"])
    assert result["legs"][0]["gap_km"] > 1e6


def test_json_has_the_choices(tmp_path, mission_file):
    result = run_to_json(tmp_path, "my_mission.py", "--goal", "propellant")
    burned = [choice["propellant_percent"] for choice in result["choices"]]
    assert result["closed"] and burned == sorted(burned) and burned[0] == pytest.approx(result["propellant_percent"])
    assert all(len(choice["dates"]) == 2 for choice in result["choices"])


@pytest.mark.parametrize("file", ["my_mission.py/result.json", "."])
def test_place_of_the_json_is_checked_before_the_run(file, mission_file, capsys, monkeypatch):
    monkeypatch.setattr(adapter.cli, "run_mission", lambda *_, **__: pytest.fail("the run has started"))
    with pytest.raises(SystemExit):
        adapter.command_line(["run", "my_mission.py", "--json", file])
    assert "cannot write to" in capsys.readouterr().err


# ---- Instructions -------------------------------------------------------------------------- #


@pytest.mark.parametrize("guide", GUIDES, ids=lambda path: path.name)
def test_commands_in_the_guides_exist(guide, capsys):
    commands = re.findall(r"(?:^|`)mgalt-stops ([^`\n]+)", guide.read_text(encoding="utf-8"), re.MULTILINE)
    assert len(commands) >= 3
    for command in commands:
        if command == "--version":
            with pytest.raises(SystemExit) as stopped:
                adapter.command_line([command])
            assert stopped.value.code == 0
        else:
            adapter.cli._parser().parse_args(shlex.split(command))


@pytest.mark.parametrize("guide", GUIDES, ids=lambda path: path.name)
def test_files_in_the_guides_exist(guide):
    text = guide.read_text(encoding="utf-8")
    files = re.findall(r"`((?:docs|examples)/[\w./]+)`", text) + re.findall(r"\]\((?!http)([^)#]+)", text)
    assert files and all((adapter.REPO_ROOT / file).exists() for file in files)


def test_skill_has_a_name_and_a_description():
    _, head, _ = SKILL.read_text(encoding="utf-8").split("---\n", 2)
    fields = dict(line.split(": ", 1) for line in head.splitlines())
    assert fields["name"] == SKILL.parent.name and 50 < len(fields["description"]) < 1024


def test_table_of_the_skill_is_right():
    """Speed changes and time of Hohmann transfers between circular orbits."""
    rows = re.findall(r"^\| (\w+) \| ([\d.]+) \| (\d+) \|", SKILL.read_text(encoding="utf-8"), re.MULTILINE)
    assert [name for name, _, _ in rows] == list(ORBITS)
    for name, need, days in rows:
        orbit = ORBITS[name]
        middle = (1 + orbit) / 2
        leave = EARTH_SPEED * abs(math.sqrt(2 - 1 / middle) - 1)
        arrive = EARTH_SPEED * abs(math.sqrt(1 / orbit) - math.sqrt(2 / orbit - 1 / middle))
        assert float(need) == pytest.approx(leave + arrive, abs=0.06)
        assert float(days) == pytest.approx(365.25 / 2 * middle**1.5, abs=1)


def test_every_start_in_the_table_is_a_valid_mission(mission_file):
    text, skill = mission_file.read_text(), SKILL.read_text(encoding="utf-8")
    rows = re.findall(r"^\| (\w+) \|.*\| `(\[.*?\])`, `(\[.*?\])` \|", skill, re.MULTILINE)
    assert len(rows) == len(ORBITS)
    for name, times, margins in rows:
        new = text.replace('"Mars")', f'"{name}")', 1)
        new = new.replace("times_of_flight=[500]", f"times_of_flight={times}")
        mission_file.write_text(new.replace("time_margins=[(100, 100)]", f"time_margins={margins}"))
        assert adapter.load_mission("my_mission.py").bodies == ("Earth", name)
