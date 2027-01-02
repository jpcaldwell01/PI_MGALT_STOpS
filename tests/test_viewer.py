"""The page that shows a finished run: its numbers, and that it is one file that works anywhere."""

import json
import math
import re
import shutil
import subprocess
import sys
import webbrowser
from dataclasses import replace
from importlib import resources

import adapter
import numpy as np
import pytest
from test_physics import random_member

from mgalt_stops import viewer
from mgalt_stops.ephemeris.constants import AU, SECONDS_PER_DAY, TU_DAYS
from mgalt_stops.flight import SPEED_UNIT, describe_flight
from mgalt_stops.pages import open_page
from mgalt_stops.solvers.flyby import gravity_assist
from mgalt_stops.viewer import page
from mgalt_stops.viewer.data import ACCELERATION, describe_run

ALL_KINDS = ["indirect_2", "direct_2", "direct_2_onoff", "direct_2_solar", "direct_2_flow", "indirect_2_solar"]
ALL_KINDS += ["indirect_5_sides", "lt_indirect", "lt_direct", "lt_direct_onoff", "lt_indirect_solar", "lt_direct_solar"]
WITH_FLYBYS = ["indirect_2", "indirect_5", "direct_2_onoff", "indirect_5_sides", "direct_2_sides"]
RATE = SPEED_UNIT / (TU_DAYS * SECONDS_PER_DAY) * ACCELERATION  # DU/TU^2 in mm/s^2


def flyable(mission):
    """A random trajectory that could be integrated."""
    for _ in range(50):
        result = adapter.result_of(mission, random_member(mission))
        if result.best.dates is not None:
            return result
    raise AssertionError("no trajectory could be integrated")


def described(result):
    """The run as the page gets it, after the way through its JSON."""
    return json.loads(page._as_json(describe_run(result)))


def script_data(text):
    return json.loads(re.search(r'<script[^>]*id="data"[^>]*>(.*?)</script>', text, re.S).group(1))


def arcs_of(flight):
    return [arc for leg in flight["legs"] for arc in leg["arcs"]]


# ---- Numbers ------------------------------------------------------------------------------------- #


@pytest.mark.parametrize("name", ALL_KINDS)
def test_terms_of_the_equations_add_up_to_the_compiled_ones(mission, name):
    m = mission(name)
    solar = "solar" in name
    for arc in arcs_of(described(flyable(m))["flights"][0]):
        for k in range(0, len(arc["day"]), 37):
            now = {column: values[k] for column, values in arc.items()}
            state = [now["radius"], 0, now["outward"] / SPEED_UNIT, now["onward"] / SPEED_UNIT, now["mass"]]
            if "first" in now:
                state = [now["first"], now["second"], now["third"], *state]
            at_one_au = now["thrust"] / (adapter.solar_power(now["radius"]) if solar else 1)
            rates = adapter.state_derivative(m, state, at_one_au, now["angle"] or 0)
            size = abs(now["pull"]) + abs(now["turning"])
            assert now["outward_rate"] == pytest.approx(rates[-3] * RATE, abs=1e-4 * size)
            assert now["onward_rate"] == pytest.approx(rates[-2] * RATE, abs=1e-4 * size)
            assert now["turning"] + now["pull"] + now["push_out"] == pytest.approx(now["outward_rate"], abs=1e-4 * size)
            assert now["mixing"] + now["push_ahead"] == pytest.approx(now["onward_rate"], abs=1e-4 * size)
            assert now["angle_rate"] == pytest.approx(rates[-4] / TU_DAYS, rel=1e-4)
            assert now["flow"] == pytest.approx(-rates[-1] / TU_DAYS, rel=1e-4, abs=1e-9)
            if "first" in now:
                size = sum(abs(now[key]) for key in now if re.match("(first|second|third)_", key))
                for name_, rate in zip(("first", "second", "third"), rates, strict=False):
                    assert now[f"{name_}_rate"] == pytest.approx(rate, abs=1e-4 * size)


@pytest.mark.parametrize("name", ALL_KINDS)
def test_costs_of_the_gaps_add_up_to_those_of_the_legs(mission, name):
    result = flyable(mission(name))
    flight = described(result)["flights"][0]
    for leg, cost in zip(flight["legs"], result.best.leg_costs, strict=True):
        match = leg["match"]
        late = match["late_weight"] * match["late_cost"]
        assert np.dot(match["weights"], match["costs"]) + late == pytest.approx(cost, rel=1e-4)
        assert match["cost"] == pytest.approx(cost, rel=1e-5)
        for gap, tolerance, part in zip(match["gaps"], match["tolerances"], match["costs"], strict=True):
            assert (gap / tolerance) ** 2 == pytest.approx(part, rel=1e-4)
    assert flight["cost"] == pytest.approx(result.best.cost, rel=1e-5)


@pytest.mark.parametrize("name", ALL_KINDS)
def test_flight_has_the_numbers_of_the_report(mission, name):
    result = flyable(mission(name))
    flight, same = described(result)["flights"][0], describe_flight(result.problem, result.best)
    assert flight["closed"] == same.closed
    assert flight["launch"] / 1000 == pytest.approx((same.dates[0] - 2440587.5) * SECONDS_PER_DAY, abs=0.01)
    assert [stop["day"] for stop in flight["encounters"]] == pytest.approx(
        [date - same.dates[0] for date in same.dates], abs=1e-3
    )
    for leg, tracks, gap in zip(flight["legs"], same.tracks, same.gaps, strict=True):
        assert leg["masses"][0] == pytest.approx(tracks[0].mass[0])
        assert leg["masses"][1] == pytest.approx(tracks[-1].mass[-1], rel=1e-6)
        assert len(leg["arcs"]) == len(tracks) == (1 if name.startswith("lt") else 2)
        assert leg["match"]["distance"] == pytest.approx(gap.distance * AU, rel=1e-5)
        assert leg["match"]["speed"] == pytest.approx(gap.speed * 1000, rel=1e-5)
    for flyby, known in zip(flight["flybys"], same.flybys, strict=True):
        assert flyby["turn"] == pytest.approx(known.turn, rel=1e-5)
        assert math.hypot(*np.add(flyby["planet"], flyby["before"])) == pytest.approx(known.speed_before, rel=1e-5)


@pytest.mark.parametrize("name", ["indirect_5", "direct_2_onoff", "lt_direct"])
def test_time_only_goes_forward_and_planets_are_met_on_their_orbits(mission, name):
    flight = described(flyable(mission(name)))["flights"][0]
    days = [day for arc in arcs_of(flight) for day in arc["day"]]
    assert days[0] == 0
    assert days[-1] == pytest.approx(flight["days"], abs=1e-4)
    assert np.all(np.diff(days) >= 0)
    for arc in arcs_of(flight):
        assert len({len(column) for column in arc.values()}) == 1
    for stop in flight["encounters"]:
        planet = flight["planets"][stop["body"]]
        steps = np.linspace(0, flight["days"], len(planet["x"]))
        place = [np.interp(stop["day"], steps, planet[axis]) for axis in "xy"]
        assert place == pytest.approx(stop["position"][:2], abs=0.003 * math.hypot(*stop["position"][:2]))


# ---- The formula of the page --------------------------------------------------------------------- #


def turned_by_the_solver(problem, member, leg, periapsis):
    """Speed after a flyby [km/s] and the turn [deg], from the solver's own function."""
    setup, body = problem.setup, leg + 1
    result = adapter.problem_module.evaluate_with_trajectory(problem, member)
    planet = result.legs[leg].arrival_planet
    known = describe_flight(problem, result).flybys[leg]
    outward = np.array([*planet[:2], 0]) / np.linalg.norm(planet[:2])
    onward = np.array([-outward[1], outward[0], 0])
    before = known.v_infinity * (known.incoming[0] * outward + known.incoming[1] * onward)
    share = (periapsis - setup.min_flyby_radius[body]) / (setup.soi_radius[body] - setup.min_flyby_radius[body])
    clockwise = bool(len(setup.genes.side) and member[setup.genes.side[leg]] == 1)
    after, _ = gravity_assist(setup, body, planet[:3], planet[3:], planet[3:] + before, share, clockwise)
    relative = after - planet[3:]
    cosine = before @ relative / np.linalg.norm(before) / np.linalg.norm(relative)
    return np.linalg.norm(after), np.degrees(np.arccos(np.clip(cosine, -1, 1)))


def distances(flyby):
    return [*np.geomspace(flyby["lowest"], flyby["sphere"], 7).tolist(), flyby["periapsis"]]


@pytest.mark.skipif(not shutil.which("node"), reason="node runs the formula of the page")
@pytest.mark.parametrize("name", WITH_FLYBYS)
def test_flyby_formula_of_the_page_is_that_of_the_solver(mission, name):
    result = flyable(mission(name))
    flybys = described(result)["flights"][0]["flybys"]
    formula = page._read("page.js").split("// >>>")[1].split("\n", 1)[1].split("// <<<")[0]
    work = json.dumps([[flyby, distances(flyby)] for flyby in flybys])
    script = f"{formula}\nconsole.log(JSON.stringify({work}.map(([f, all]) => all.map((d) => passPlanet(f, d)))));"
    done = subprocess.run(["node", "-"], input=script, capture_output=True, text=True, encoding="utf-8", check=True)
    for leg, (flyby, found) in enumerate(zip(flybys, json.loads(done.stdout), strict=True)):
        for periapsis, one in zip(distances(flyby), found, strict=True):
            speed, turn = turned_by_the_solver(result.problem, result.best.member, leg, periapsis)
            assert one["speed"] == pytest.approx(speed, rel=1e-6)
            assert one["turn"] == pytest.approx(turn, rel=1e-4, abs=1e-4)
        assert found[-1]["speed"] == pytest.approx(flyby["speed_after"], rel=1e-5)  # as flown


def test_there_is_only_one_formula_in_the_page():
    """Everything else comes from Python. Trigonometry is a sign of the opposite, apart from the pictures."""
    script = page._read("page.js")
    assert script.count("Math.asin") == 1
    assert not re.search(r"1\.327|39\.47|149[56]\d{5}|58\.13", script)  # constants of the model


# ---- The file ------------------------------------------------------------------------------------ #


@pytest.mark.parametrize("name", ALL_KINDS)
def test_page_is_one_small_file_without_links(mission, name, tmp_path):
    file = viewer.write_viewer(flyable(mission(name)), tmp_path / "new" / "viewer.html", seed=7)
    text = file.read_text(encoding="utf-8")
    assert file == tmp_path / "new" / "viewer.html"
    assert file.stat().st_size < 2e6
    assert "@@" not in text
    assert set(re.findall(r"https?://[^\s\"'<)]+", text)) <= {"http://www.w3.org/2000/svg"}  # a name, not a link
    assert not re.search(r"<link|\bsrc=|@import|url\(|fetch\(|XMLHttpRequest|import\(", text)
    assert ["Seed", "7"] in script_data(text)["facts"]


def test_five_legs_stay_below_two_megabytes(mission, tmp_path):
    file = viewer.write_viewer(flyable(mission("indirect_5")), tmp_path / "viewer.html")
    assert file.stat().st_size < 2e6


def test_open_trajectory_says_that_it_is_no_flight(mission):
    result = flyable(mission("indirect_2"))
    data = described(result)["flights"][0]
    assert not data["closed"]
    assert re.fullmatch(
        r"Between \w+ and \w+ the two arcs miss each other by [\d,]+ km and [\d,.]+ m/s\.", data["verdict"]
    )
    text = page.render(describe_run(result))
    assert text.index('id="verdict"') < text.index('id="map"')


def test_closed_trajectory_says_so(mission):
    m = mission("direct_2_onoff")
    for _ in range(50):
        result = adapter.loosened_result(m, random_member(m))
        if result.best.dates is not None and result.problem.is_closed(result.best):
            break
    data = described(result)["flights"][0]
    assert data["closed"]
    assert data["verdict"] == "The arcs meet within the tolerances."


@pytest.mark.parametrize("name", ["indirect_2", "lt_direct"])
def test_page_without_a_trajectory_still_works(mission, name, tmp_path):
    result = adapter.failed_result(flyable(mission(name)))
    file = viewer.write_viewer(result, tmp_path / "viewer.html")
    (flight,) = script_data(file.read_text(encoding="utf-8"))["flights"]
    assert flight["legs"] == []
    assert "could not be integrated" in flight["verdict"]


def test_choices_of_the_run_are_all_in_the_page(mission):
    m = mission("direct_2_onoff")
    results = [flyable(m) for _ in range(3)]
    result = replace(results[0], choices=[one.best for one in results])
    flights = described(result)["flights"]
    assert [flight["propellant"] for flight in flights] == pytest.approx([r.best.propellant for r in results], rel=1e-5)
    assert len(page.render(describe_run(result))) < 2e6


def test_names_cannot_break_out_of_the_page():
    evil = "</script><script>alert('@@data@@')</script>&"
    data = {"title": evil, "bodies": [evil], "flights": []}
    text = page.render(data)
    assert text.count("<script") == page._read("page.html").count("<script")
    assert "<title>&lt;/script&gt;" in text
    assert script_data(text) == data


def test_script_never_writes_text_as_html():
    script = page._read("page.js")
    (line,) = re.findall(r"^.*(?:innerHTML|outerHTML|insertAdjacentHTML|document\.write).*$", script, re.M)
    assert "<math" in line  # only formulas, which the script itself contains


def test_every_part_that_the_script_looks_for_is_in_the_page():
    used = set(re.findall(r'\$\("([\w-]+)"\)', page._read("page.js")))
    there = re.findall(r'id="([\w-]+)"', page._read("page.html"))
    assert used <= set(there)
    assert len(there) == len(set(there))


def test_template_belongs_to_the_package():
    folder = resources.files("mgalt_stops.viewer")
    assert all(folder.joinpath(f"page.{kind}").is_file() for kind in ("html", "css", "js"))


# ---- Opening it ---------------------------------------------------------------------------------- #


def test_page_opens_in_the_browser(monkeypatch, tmp_path):
    opened = []
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(webbrowser, "open", lambda address: opened.append(address) or True)
    assert open_page(tmp_path / "a page.html")
    assert opened == [(tmp_path / "a page.html").resolve().as_uri()]


def test_no_display_is_no_error(monkeypatch, tmp_path):
    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.delenv("DISPLAY", raising=False)
    monkeypatch.delenv("WAYLAND_DISPLAY", raising=False)
    monkeypatch.setattr(webbrowser, "open", lambda address: pytest.fail("there is no display"))
    assert not open_page(tmp_path / "viewer.html")


def test_broken_browser_is_no_error(monkeypatch, tmp_path):
    def broken(address):
        raise webbrowser.Error("no browser")

    monkeypatch.setattr(sys, "platform", "darwin")
    monkeypatch.setattr(webbrowser, "open", broken)
    assert not open_page(tmp_path / "viewer.html")


# ---- The command ------------------------------------------------------------------------------- #


def test_command_writes_and_opens_it_in_place_of_plots(monkeypatch, tmp_path, capsys):
    opened, file = [], tmp_path / "new folder" / "flight.html"
    monkeypatch.setattr(adapter.cli, "open_page", lambda file: opened.append(file) or True)
    monkeypatch.setattr(adapter.cli, "_show", lambda _: pytest.fail("it opened the plots"))
    adapter.command_line(["run", "tiny", "--seed", "1", "--quiet", "--view", str(file)])
    assert opened == [file]
    assert "Earth" in file.read_text(encoding="utf-8")
    assert f"Opened {file}" in capsys.readouterr().out


def test_command_checks_the_place_before_the_run(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(adapter.cli, "run_mission", lambda *_, **__: pytest.fail("it ran"))
    with pytest.raises(SystemExit):
        adapter.command_line(["run", "tiny", "--view", str(tmp_path)])
    assert "it is a folder" in capsys.readouterr().err
