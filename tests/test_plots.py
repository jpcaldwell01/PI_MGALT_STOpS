"""Figures of a finished run: what they show, not how they look."""

import logging
import warnings

import adapter
import matplotlib.pyplot as plt
import numpy as np
import pytest
from adapter import AU, TU
from matplotlib.backend_bases import FigureManagerBase
from matplotlib.dates import num2date
from matplotlib.transforms import Bbox
from test_physics import random_member

SPEED = AU / TU  # DU/TU [km/s]
MISSIONS = [
    "indirect_2",
    "indirect_5",
    "direct_2",
    "direct_2_onoff",
    "direct_2_solar",
    "lt_indirect",
    "lt_direct_solar",
]


def finished(mission, name, islands=("DE", "LM"), **changes):
    """A short run of a mission."""
    return adapter.run_with_progress(adapter.set_algorithms(mission(name), islands=islands, migrations=1, **changes))[0]


def axes_named(figure, label):
    return next(axes for axes in figure.axes if axes.get_ylabel() == label)


# ---- The flight ---------------------------------------------------------------------------- #


@pytest.mark.parametrize("name", MISSIONS)
def test_thrust_and_angle_are_those_of_the_equations_of_motion(mission, name):
    """The acceleration at each point, without that of the Sun, is the thrust that is drawn divided by the mass."""
    m = mission(name)
    x = random_member(m)
    tracks = [track for leg in adapter.flight_of(m, x, points=10**6).tracks for track in leg]
    points, forces = [], []
    for arc in adapter.arcs(m, x):
        for state in arc.points[1:-1:80]:  # not at the ends, where the engine may switch
            radius, _, v_rad, v_tan, mass = state[-5:]
            rates = arc.rates(state)[-3:-1] - [v_tan**2 / radius - adapter.MU / radius**2, -v_rad * v_tan / radius]
            points.append((radius, v_rad, v_tan, mass))
            forces.append(rates * mass * AU * 1000 / TU**2)
    radius, speed, mass, thrust, angle = (
        np.concatenate([getattr(track, name) for track in tracks])
        for name in ("radius", "speed", "mass", "thrust", "angle")
    )
    checked = 0
    for (r, v_rad, v_tan, kg), (radial, tangential) in zip(points, forces, strict=True):
        # The same place on the drawn flight, if one of its points is there
        distance = np.abs(radius - r) + np.abs(speed / SPEED - np.hypot(v_rad, v_tan)) + np.abs(mass / kg - 1)
        i = np.argmin(distance)
        if distance[i] > 1e-9:
            continue
        checked += 1
        assert thrust[i] == pytest.approx(np.hypot(radial, tangential), rel=1e-6, abs=1e-9)
        if thrust[i] > 1e-6:
            gap = angle[i] - np.degrees(np.arctan2(radial, tangential))
            assert (gap + 180) % 360 - 180 == pytest.approx(0, abs=1e-3)
        else:
            assert np.isnan(angle[i])
    assert checked > 3


@pytest.mark.parametrize("name", ["direct_2_onoff", "lt_direct_solar"])
def test_no_angle_and_no_arrow_where_the_engine_is_off(mission, name):
    m = mission(name)
    result = adapter.result_of(m, random_member(m))
    flight = adapter.flight_of(m, result.best.member)
    figure = adapter.figure_of(result, "time_history")
    angles = adapter.drawn(axes_named(figure, "Angle (deg)"), "leg 1")
    off = [(t.dates[t.thrust == 0]) for t in flight.tracks[0]]
    assert sum(map(len, off)) > 0
    edges = np.concatenate(
        [t.dates[np.flatnonzero(np.diff(t.thrust == 0)) + i] for t in flight.tracks[0] for i in (0, 1)]
    )
    edges = np.concatenate((edges, [t.dates[i] for t in flight.tracks[0] for i in (0, -1)]))
    inside = np.setdiff1d(np.round(np.concatenate(off), 6), np.round(edges, 6))
    assert not np.isin(np.round(angles[:, 0] + 2440587.5, 6), inside).any()

    view = adapter.figure_of(result, "trajectory").axes[-2]  # the closest one, before the list of planets
    assert len(adapter.drawn(view, "leg 1 coast")) and len(adapter.drawn(view, "leg 1 thrust"))
    arrows = [arrow for arrow in view.collections if arrow.get_gid() == "leg 1 direction"]
    running = sum(len(set(t.segment[t.thrust > 0])) for t in flight.tracks[0])
    assert sum(len(arrow.get_offsets()) for arrow in arrows) == running


@pytest.mark.parametrize("name", ["indirect_5", "direct_2_onoff", "direct_2_sides", "indirect_2_solar"])
def test_flybys_are_those_of_the_solver(mission, name):
    """The speeds before and after agree with the states that the solver starts its arcs with."""
    m = mission(name)
    x = random_member(m)
    solved, flight = adapter.evaluate(m, x), adapter.flight_of(m, x)
    assert [flyby.encounter.number for flyby in flight.flybys] == list(range(2, m.legs + 1))
    for leg, flyby in enumerate(flight.flybys):
        before, after = solved.backward_start[leg], solved.forward_start[leg + 1]
        assert flyby.speed_before == pytest.approx(np.hypot(*before[2:4]) * SPEED, rel=1e-9)
        assert flyby.speed_after == pytest.approx(np.hypot(*after[2:4]) * SPEED, rel=1e-9)
        assert flyby.height >= flyby.lowest > 0
        turn = np.degrees(np.arccos(np.clip(flyby.incoming @ flyby.outgoing, -1, 1)))
        assert turn == pytest.approx(flyby.turn, abs=0.2)  # seen from the north, so a little less than in space


def test_open_trajectories_show_their_gaps(mission):
    m = mission("indirect_2")
    x = random_member(m)
    solved, flight = adapter.evaluate(m, x), adapter.flight_of(m, x)
    for leg, gap in enumerate(flight.gaps):
        (r1, a1), (r2, a2) = solved.forward_end[leg, :2], solved.backward_end[leg, :2]
        assert gap.distance == pytest.approx(
            np.sqrt(r1**2 + r2**2 - 2 * r1 * r2 * np.cos(np.radians(a1 - a2))), rel=1e-6
        )
    for closed in (False, True):
        result = adapter.loosened_result(m, x) if closed else adapter.result_of(m, x)
        figure = adapter.figure_of(result, "trajectory")
        gaps = [line for line in figure.axes[0].lines if line.get_gid() == "gap"]
        assert len(gaps) == (0 if closed else 2)
        words = " ".join(text.get_text() for text in figure.axes[-1].texts)
        assert ("NOT CLOSED" in words, "gap" in words) == (not closed, not closed)


# ---- Figures ------------------------------------------------------------------------------- #


def test_time_history_has_dates_and_units(mission):
    m = mission("direct_2_solar")
    x = random_member(m)
    figure = adapter.figure_of(adapter.result_of(m, x), "time_history")
    labels = [axes.get_ylabel() for axes in figure.axes if axes.get_ylabel()]
    assert labels == ["Thrust (N)", "Angle (deg)", "Mass (kg)", "Distance (AU)", "Speed (km/s)"]
    times = adapter.drawn(axes_named(figure, "Distance (AU)"), "leg 1")[:, 0]
    assert abs((num2date(min(times)).replace(tzinfo=None) - adapter.from_jd(x[0])).total_seconds()) < 1


@pytest.mark.parametrize("name", ["indirect_5", "direct_2_solar"])
def test_all_texts_are_inside_the_figure(mission, name):
    m = mission(name)
    result = adapter.result_of(m, random_member(m))
    for which in ("trajectory", "time_history", "flybys", "summary"):
        figure = adapter.figure_of(result, which)
        figure.canvas.draw()
        page = figure.bbox.padded(1)
        for axes in figure.axes:
            for text in axes.texts:
                box = text.get_window_extent()
                assert Bbox.intersection(box, page).size == pytest.approx(box.size), (which, text.get_text())
        plt.close(figure)


def test_labels_of_flybys_close_together_do_not_cover_each_other():
    x, lengths = [0, 10, 25, 40, 300, 320, 600, 610], [100] * 8
    rows, left = adapter.rows_of_labels(x, lengths)
    spans = [(at - 100, at + 8) if other else (at - 8, at + 100) for at, other in zip(x, left, strict=True)]
    for i, (start, end) in enumerate(spans):
        for j in range(len(x)):
            if i != j and rows[i] == rows[j]:
                assert spans[j][0] >= end or spans[j][1] <= start
            if i != j and rows[j] > rows[i]:  # its line comes down
                assert not start < x[j] < end


def test_figures_follow_the_run(mission, tmp_path):
    """Which files there are, and that the run is in the figure of the convergence up to its last evaluation."""
    settings = dict(plt.rcParams)
    result = finished(mission, "indirect_2", ("DE", "GA", "PSO", "MBH", "LM", "SURROGATE", "GENERATIVE"))
    assert adapter.save_plots(result, tmp_path / "new" / "folder", "svg") == [
        f"{name}.svg" for name in ("summary", "trajectory", "time_history", "flybys", "convergence", "leg_costs")
    ]
    assert not plt.get_fignums()
    assert dict(plt.rcParams) == settings
    assert "Mars" in (tmp_path / "new" / "folder" / "trajectory.svg").read_text(encoding="utf-8")

    axes = adapter.figure_of(result, "convergence").axes[0]
    x = np.concatenate([line.get_xdata() for line in axes.lines if len(line.get_xdata()) > 2])
    assert max(x) == result.evaluations
    lowest = np.nanmin([np.nanmin(line.get_ydata()) for line in axes.lines if len(line.get_xdata()) > 2])
    assert lowest == pytest.approx(result.best.cost)


def test_single_legs_and_failed_runs_have_fewer_figures(mission):
    one = finished(mission, "lt_direct")
    assert list(adapter.plotting.figures_of(one)) == ["summary", "trajectory", "time_history", "convergence"]
    failed = adapter.failed_result(one)
    assert list(adapter.plotting.figures_of(failed)) == ["convergence"]
    adapter.figure_of(failed, "convergence")


def test_propellant_of_all_closed_trajectories(mission):
    """Also for the goal 'cost', where the islands do not say what their trajectories burn."""
    m = adapter.loosen_tolerances(mission("lt_direct"), 1e9)
    x = random_member(m)
    result = adapter.result_with_island(m, [x, x, random_member(m)])
    axes = adapter.figure_of(result, "propellant").axes[0]
    days, burned = axes.lines[0].get_data()
    assert len(days) == 2  # the same one only once
    solved = adapter.evaluate(m, x)
    share = 1 - solved.forward_end[0, 4] / solved.forward_start[0, 4]
    assert np.min(np.hypot(days - x[-1], burned - share)) < 1e-9
    assert axes.get_xlabel() == "Flight time (days)"


# ---- Without a display --------------------------------------------------------------------- #


def test_no_warning_from_matplotlib_without_a_display(mission, caplog, capsys):
    m = mission("lt_direct")
    with warnings.catch_warnings(), caplog.at_level(logging.WARNING):
        warnings.simplefilter("error")
        adapter.cli.report(adapter.result_of(m, random_member(m)))
    assert "--save-plots" in caplog.text
    assert "Optimization Complete" in capsys.readouterr().out


@pytest.mark.parametrize(
    "platform, environment, windows",
    [
        ("linux", {}, False),
        ("linux", {"DISPLAY": ":0"}, True),
        ("linux", {"WAYLAND_DISPLAY": "wayland-0"}, True),
        ("linux", {"DISPLAY": ":0", "MPLBACKEND": "Agg"}, False),
        ("win32", {}, True),
        ("win32", {"MPLBACKEND": "agg"}, False),
    ],
)
def test_display_is_known_before_the_run(monkeypatch, platform, environment, windows):
    for name in ("DISPLAY", "WAYLAND_DISPLAY", "MPLBACKEND"):
        monkeypatch.delenv(name, raising=False)
    for name, value in environment.items():
        monkeypatch.setenv(name, value)
    monkeypatch.setattr("sys.platform", platform)
    assert adapter.cli.has_display() == windows


def test_windows_open_with_a_display(mission, monkeypatch):
    m, shown = mission("lt_direct"), []
    monkeypatch.setattr(plt, "get_backend", lambda: "TkAgg")
    monkeypatch.setattr(plt, "show", lambda: shown.extend(plt.get_fignums()))
    plt.close("all")
    adapter.cli.report(adapter.result_of(m, random_member(m)))
    plt.close("all")
    assert len(shown) >= 3


class TkWindow:
    """Full HD with the desktop at 150 %."""

    def __init__(self):
        self.places = []

    def wm_geometry(self, place):
        self.places.append(place)

    def winfo_fpixels(self, length):
        return 144

    def winfo_screenwidth(self):
        return 1920

    def winfo_screenheight(self):
        return 1080


class QtWindow:
    """The same without the task bar, already in the units of the desktop."""

    def screen(self):
        return self

    def availableGeometry(self):
        return self

    def width(self):
        return 1280

    def height(self):
        return 672


class StrangeWindow:
    def winfo_screenheight(self):
        raise RuntimeError("no screen")


@pytest.mark.parametrize("window, height", [(TkWindow, 590), (QtWindow, 592), (StrangeWindow, None), (None, None)])
def test_windows_fit_on_the_screen_and_have_names(mission, monkeypatch, tmp_path, window, height):
    m, titles = mission("lt_direct"), {}
    window = window and window()
    monkeypatch.setattr(FigureManagerBase, "window", window, raising=False)
    monkeypatch.setattr(FigureManagerBase, "set_window_title", lambda self, title: titles.update({self: title}))
    result = adapter.result_of(m, random_member(m))
    before = plt.get_fignums()
    figures = adapter.plotting.plot_result(result)
    assert [titles[figure.canvas.manager] for figure in figures.values()] == list(figures)
    assert list(figures) == list(adapter.plotting.figures_of(result))
    assert len(plt.get_fignums()) == len(before) + len(figures)  # nothing else stays open
    for name, figure in figures.items():
        wide, high = figure.get_size_inches() * figure.dpi
        as_saved = adapter.plotting.figures_of(result)[name](result)
        assert tuple(figure.get_size_inches()) == tuple(as_saved.get_size_inches())  # so nothing is laid out anew
        if height:
            assert high <= height + 1e-6 and wide <= 1260 + 1e-6 and figure.dpi <= as_saved.dpi
        else:
            assert figure.dpi == as_saved.dpi
    if isinstance(window, TkWindow):  # all at the top, and none past the right edge, with a frame of 23 pixels
        left = [int(place.removeprefix("+").removesuffix("+0")) for place in window.places]
        widths = [1.5 * figure.get_figwidth() * figure.dpi + 23 for figure in figures.values()]
        assert len(set(left)) > 1
        assert all(x >= 0 and x + width <= 1920 for x, width in zip(left, widths, strict=True))
    plt.close("all")
