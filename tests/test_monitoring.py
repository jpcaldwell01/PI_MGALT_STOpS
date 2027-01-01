"""Watching a run: the line in the terminal, the live page, and that neither can disturb the run."""

import io
import logging
import os
import re
import subprocess
import sys
from html.parser import HTMLParser

import adapter
import numpy as np
import pytest
from adapter import LivePage, TerminalView, Tracker, island_step


class Terminal(io.StringIO):
    """A terminal without a size, so it counts as 80 characters wide."""

    def isatty(self):
        return True

    def screen(self):
        """The lines that a person sees at the end."""
        lines = []
        for line in self.getvalue().split("\n"):
            shown = ""
            for text in line.split("\r"):
                assert len(text) < 80, "it would go on in a second line"
                shown = text + shown[len(text) :]
            lines.append(shown.rstrip())
        return lines


class Clock:
    now = 100.0

    def __call__(self):
        return self.now


class Page(HTMLParser):
    """Checks that every tag is closed, and collects the text."""

    def __init__(self, file):
        super().__init__()
        self.open, self.text, self.tags = [], [], []
        self.feed(file.read_text(encoding="utf-8"))
        self.close()
        assert not self.open
        self.text = " ".join(" ".join(self.text).split())

    def handle_starttag(self, tag, attributes):
        self.tags.append((tag, dict(attributes)))
        if tag not in ("meta", "br"):
            self.open.append(tag)

    def handle_startendtag(self, tag, attributes):
        self.tags.append((tag, dict(attributes)))

    def handle_endtag(self, tag):
        assert self.open.pop() == tag

    def handle_data(self, data):
        if self.open and self.open[-1] not in ("style", "script"):
            self.text.append(data)

    @property
    def refreshes(self):
        return any(attributes.get("http-equiv") == "refresh" for _, attributes in self.tags)


def small(mission, name="indirect_2", **changes):
    return adapter.set_algorithms(mission(name), migrations=1, islands=("DE", "LM", "SURROGATE"), **changes)


# ---- The run does not notice ---------------------------------------------------------------- #


@pytest.mark.parametrize("parallel", [False, True])
def test_runs_are_the_same_with_and_without_monitors(mission, tmp_path, parallel):
    m = small(mission, parallel=parallel)
    with TerminalView(Terminal(), interval=0) as view, LivePage(tmp_path / "run.html", interval=0) as page:
        watched = adapter.run_monitored(m, view, page)
    alone = adapter.run_monitored(m)
    assert not view.failed and not page.failed
    assert watched.evaluations == alone.evaluations
    for a, b in zip(sum(watched.islands, []), sum(alone.islands, []), strict=True):
        np.testing.assert_array_equal(a.all_costs, b.all_costs)
        np.testing.assert_array_equal(a.members, b.members)
    np.testing.assert_array_equal(watched.best.member, alone.best.member)


def test_a_monitor_that_fails_does_not_stop_the_run(mission, tmp_path, caplog):
    class Broken(Terminal):
        def write(self, text):
            raise BrokenPipeError("nobody listens")

    def no_drawing(*_):
        raise ZeroDivisionError

    page = LivePage(tmp_path / "run.html", interval=0)
    page._trajectory = no_drawing
    with caplog.at_level(logging.WARNING), TerminalView(Broken()) as view, page:
        result = adapter.run_monitored(small(mission), view, page)
    assert result.evaluations > 0
    assert sorted(record.getMessage().split()[0] for record in caplog.records) == ["LivePage", "TerminalView"]


def test_a_function_of_the_user_may_still_stop_the_run(mission):
    def stop(progress):
        raise KeyError("enough")

    with pytest.raises(KeyError, match="enough"):
        adapter.run_monitored(small(mission), stop)


def test_monitors_do_not_load_matplotlib():
    """It takes a second, and may look for a display."""
    code = "import sys, mgalt_stops.cli, mgalt_stops.monitoring; sys.exit('matplotlib' in sys.modules)"
    assert subprocess.run([sys.executable, "-c", code], check=False).returncode == 0


# ---- Terminal ------------------------------------------------------------------------------- #


def test_line_is_rewritten_and_messages_stay_above_it():
    terminal = Terminal()
    view = TerminalView(terminal, interval=0)
    handler = logging.StreamHandler(view)
    with view:
        view(island_step(0, 0, 1, score=3e5, evaluations=100))
        view(island_step(0, 0, 5, score=2e4, evaluations=500))
        handler.emit(logging.makeLogRecord({"msg": "a message"}))
        assert terminal.screen()[0] == "a message"
        assert "DE 5/10" in terminal.screen()[1] and "best cost 20,000, not closed" in terminal.screen()[1]
        view(island_step(1, 1, 5, score=1e-7, evaluations=500, model_quality=0.5))
        line = terminal.screen()[1]
        assert "round 1/2" in line and "GA 5/10" in line and "best cost 1e-07, closed" in line and "58%" in line
    assert terminal.screen() == ["a message", ""]  # the report comes next


def test_line_stays_when_the_run_is_stopped():
    terminal = Terminal()
    with pytest.raises(KeyboardInterrupt), TerminalView(terminal) as view:
        view(island_step(0, 1, 3, score=12, evaluations=100))
        raise KeyboardInterrupt
    last, empty = terminal.screen()
    assert "GA 3/10" in last and not empty


def test_line_is_not_rewritten_for_every_step():
    terminal = Terminal()
    view = TerminalView(terminal, interval=60)
    for step in range(1, 11):
        view(island_step(0, 0, step, score=12, evaluations=100 * step))
    assert terminal.getvalue().count("\r") == 1
    view(island_step(0, 1, 1, score=12, evaluations=100))  # but at once for the next island
    assert terminal.getvalue().count("\r") == 2


def test_line_fits_after_the_window_got_narrower(monkeypatch):
    terminal, width = Terminal(), [120]
    monkeypatch.setattr(TerminalView, "_width", lambda self: width[0])
    view = TerminalView(terminal, interval=0)
    view(island_step(0, 0, 1, score=3e5, evaluations=100, model_quality=0.5))
    view.tracker.now += 5
    view(island_step(0, 0, 2, score=3e5, evaluations=100, model_quality=0.5))
    for action in (
        lambda: view.write("a message\n"),
        lambda: view(island_step(0, 0, 3, score=3e5, evaluations=100)),
        lambda: view.close(False),
    ):
        width[0] -= 30
        start = len(terminal.getvalue())
        action()
        written = terminal.getvalue()[start:].replace("\n", "\r").split("\r")
        assert max(map(len, written)) < width[0]


def test_propellant_in_the_line(mission):
    """In the second stage too, and there is room for it in 80 characters."""
    terminal, problem = Terminal(), adapter.problem_with_goal(mission("direct_2"), "propellant")
    view = TerminalView(terminal, interval=0)
    clock = view.tracker.clock = Clock()
    for step in (1, 2):
        clock.now += 30
        view(island_step(0, 0, step, score=0.341, evaluations=100, problem=problem))
    line = terminal.screen()[0]
    assert "best 34.10 % burned, closed" in line and "stage 2 left" in line and "DE 2/10" in line
    view(island_step(2, 2, 3, score=0.195, evaluations=100, phase="trajectory", problem=problem))
    assert "second stage 3/10" in terminal.screen()[0] and "19.50 %" in terminal.screen()[0]


@pytest.mark.parametrize("workers, known_from, left", [(1, 1, 90), (4, 4, 10 / 5.5 * 4.5), (16, 10, 0)])
def test_time_left_in_the_second_stage(mission, workers, known_from, left):
    """Each trajectory takes 10 s in its thread. Too early nobody can know that."""
    problem = adapter.problem_with_threads(mission("direct_2"), workers)
    clock = Clock()
    tracker = Tracker(clock)
    tracker.update(island_step(2, 1, 10, score=0.3, evaluations=100, problem=problem))
    for step in range(11):
        clock.now += 10 if step and (step - 1) % workers == 0 else 0
        tracker.update(island_step(2, 2, step, score=0.2, evaluations=100, phase="trajectory", problem=problem))
        assert (tracker.time_left is None) == (step < known_from)
        if step == known_from:
            assert tracker.time_left.seconds == pytest.approx(left)
    assert tracker.time_left.seconds == 0


@pytest.mark.parametrize(
    "options, is_terminal, term, live",
    [
        ([], True, "xterm", True),
        ([], True, None, True),  # Windows
        ([], True, "dumb", False),
        ([], False, "xterm", False),
        (["--progress", "log"], True, "xterm", False),
        (["--progress", "live"], False, "xterm", True),
        (["--quiet"], True, "xterm", False),
    ],
)
def test_command_line_chooses_how_to_show_progress(monkeypatch, options, is_terminal, term, live):
    stream = Terminal() if is_terminal else io.StringIO()
    monkeypatch.setattr(sys, "stderr", stream)
    monkeypatch.delenv("TERM", raising=False)
    if term:
        monkeypatch.setenv("TERM", term)
    calls = []
    monkeypatch.setattr(adapter.cli, "run_mission", lambda *_, **options: calls.append(options.values()))
    adapter.command_line(["run", "tiny", *options])
    assert any(isinstance(argument, TerminalView) for argument in calls[0]) == live


def test_output_to_a_file_has_plain_lines(tmp_path):
    """The whole command, in a process of its own, as a job on a server would run it."""
    page = tmp_path / "live" / "run.html"
    command = [
        sys.executable,
        "-m",
        "mgalt_stops",
        "run",
        "tiny",
        "--seed",
        "1",
        "--live-page",
        str(page),
        "--no-plots",
    ]
    done = subprocess.run(command, capture_output=True, text=True, encoding="utf-8", check=True)
    assert "\r" not in done.stderr.replace("\r\n", "\n")
    lines = [line for line in done.stderr.splitlines() if "generation" in line]
    assert len(lines) > 5 and all("migration" in line and "best" in line for line in lines)
    assert "Finished" in Page(page).text


# ---- Estimates ------------------------------------------------------------------------------ #


def test_time_left_and_speed():
    """Two islands, 1 s and 3 s for each step, in three rounds."""
    clock = Clock()
    tracker = Tracker(clock)
    clock.now += 50  # compiling, which says nothing about the islands
    shares = []
    for migration in range(3):
        for island, seconds in enumerate((1, 3)):
            for step in range(1, 11):
                clock.now += seconds
                tracker.update(island_step(migration, island, step, score=5.0, evaluations=step * 60))
                shares.append(tracker.share)
                left = (2 - migration) * 40 + (10 - step) * seconds + (30 if island == 0 else 0)
                if migration:
                    assert tracker.time_left.seconds == pytest.approx(left, abs=8)
                    assert not tracker.time_left.rough
                elif step > 1:
                    assert tracker.time_left.rough == (island == 0)
                    assert left / 5 < tracker.time_left.seconds < left * 1.5
                if step == 10:
                    assert tracker.rate == pytest.approx(60 / seconds, rel=0.2)
    assert shares == sorted(shares) and shares[-1] == 1
    assert tracker.evaluations == 6 * 600
    assert tracker.time_left.seconds == 0


def test_steps_of_mbh_go_forward():
    tracker, shares = Tracker(Clock()), []
    for phase in ("global search", "global basins", "local search", "local basins"):
        for step in (1, 2):
            tracker.update(
                island_step(
                    0, 0, step, score=5.0, evaluations=10, steps=2, phase=phase, algorithms=("MBH",), migrations=0
                )
            )
            shares.append(tracker.share)
    assert shares == pytest.approx(np.arange(1, 9) / 8)


@pytest.mark.parametrize("seconds, text", [(0, "0:00"), (59.7, "1:00"), (725, "12:05"), (3725, "1:02:05")])
def test_clock_time(seconds, text):
    assert adapter.clock_time(seconds) == text


# ---- Live page ------------------------------------------------------------------------------ #


@pytest.mark.parametrize("name", ["indirect_5", "lt_direct_solar"])
def test_live_page_during_and_after_a_run(mission, tmp_path, name):
    file, pages = tmp_path / "run.html", []
    m = small(mission, name)
    page = LivePage(file, m.config, interval=0)
    assert "Starting" in Page(file).text

    def read(progress):
        page._next = 0
        if len(pages) < 3 or progress.step == progress.steps:
            page(progress)
            pages.append((progress, Page(file)))

    with page:
        result = adapter.run_monitored(m, read)
        page.finish(result)
    assert os.listdir(tmp_path) == ["run.html"]
    for progress, seen in pages:
        assert seen.refreshes and "Running" in seen.text
        assert f"{progress.phase} {progress.step} of {progress.steps}" in seen.text
    last = Page(file)
    assert not last.refreshes and "Finished" in last.text
    assert f"{result.evaluations:,}" in last.text
    dates = [f"{adapter.from_jd(date):%d %b %Y}" for date in (result.best.dates[0, 0], *result.best.dates[:, 1])]
    assert all(date in last.text for date in dates)
    for body in m.config.bodies:
        assert body in last.text


def test_live_page_says_if_the_run_was_stopped(mission, tmp_path):
    def stop(progress):
        if progress.step == 2:
            raise KeyboardInterrupt

    with pytest.raises(KeyboardInterrupt), LivePage(tmp_path / "run.html") as page:
        adapter.run_monitored(small(mission), page, stop)
    seen = Page(tmp_path / "run.html")
    assert "Stopped" in seen.text and not seen.refreshes


def test_live_page_waits_if_the_file_is_in_use(tmp_path, monkeypatch, caplog):
    """On Windows a file cannot be replaced while another program reads it."""
    page = LivePage(tmp_path / "run.html", interval=0)
    replace, calls = os.replace, []

    def busy(*files):
        calls.append(files)
        if len(calls) != 9:
            raise PermissionError("in use")
        replace(*files)

    monkeypatch.setattr(os, "replace", busy)
    monkeypatch.setattr("time.sleep", lambda seconds: None)
    page(island_step(0, 0, 1, score=3e5, evaluations=100))  # five attempts, and none works
    assert "Starting" in Page(tmp_path / "run.html").text and len(caplog.records) == 1
    page._next = 0
    page(island_step(0, 0, 2, score=3e5, evaluations=200))  # works at the fourth
    assert "generation 2 of 10" in Page(tmp_path / "run.html").text
    assert not page.failed and len(caplog.records) == 1


@pytest.mark.parametrize("busy_for, works", [(1.5, True), (60, False)])
def test_last_page_waits_longer(tmp_path, monkeypatch, caplog, busy_for, works):
    """A program that holds the file for a second must not leave a page behind that says 'Running' for good."""
    file, slept, replace = tmp_path / "run.html", [], os.replace

    def busy(*files):
        if sum(slept) < busy_for:
            raise PermissionError("in use")
        replace(*files)

    page = LivePage(file, interval=0)
    with page:
        page(island_step(0, 0, 1, score=3e5, evaluations=100))
        monkeypatch.setattr(os, "replace", busy)
        monkeypatch.setattr("time.sleep", slept.append)
    assert sum(slept) <= 3
    assert ("Finished" in Page(file).text) == works
    assert ("The run is over" in caplog.text) != works
    assert os.listdir(tmp_path) == ["run.html"]


def test_command_line_says_if_the_page_is_in_use(tmp_path, monkeypatch, capsys):
    def busy(*files):
        raise PermissionError(13, "in use", str(files[0]), None, str(files[1]))

    monkeypatch.setattr(os, "replace", busy)
    with pytest.raises(SystemExit) as stop:
        adapter.command_line(["run", "demo_long", "--live-page", str(tmp_path / "run.html")])
    message = capsys.readouterr().err
    assert stop.value.code == 2 and "run.html: in use" in message and ".new" not in message
    assert not os.listdir(tmp_path)


def test_ctrl_c_ends_the_command_with_one_line(tmp_path, monkeypatch, capsys):
    def interrupted(mission, seed, on_progress):
        on_progress(island_step(0, 0, 1, score=3e5, evaluations=100))
        raise KeyboardInterrupt

    monkeypatch.setattr(adapter.cli, "optimize", interrupted)
    page = tmp_path / "run.html"
    with pytest.raises(SystemExit) as stop:
        adapter.command_line(["run", "tiny", "--no-plots", "--live-page", str(page)])
    assert stop.value.code == 130
    assert capsys.readouterr().err.count("Stopped with Ctrl+C") == 1
    assert "Stopped" in Page(page).text
    with pytest.raises(KeyboardInterrupt):  # programs that call the function decide themselves
        adapter.cli.run_mission("tiny", plots=False)


def test_numbers_do_not_cover_the_name_of_the_axis(mission, tmp_path):
    page, problem = (
        LivePage(tmp_path / "run.html", interval=0),
        adapter.problem_with_goal(mission("direct_2"), "propellant"),
    )
    page._trajectory = lambda *_: ""
    for step, score in enumerate((0.373, 0.33), 1):
        page._next = 0
        page(island_step(0, 0, step, score=score, evaluations=100 * step, problem=problem))
    svg = (tmp_path / "run.html").read_text(encoding="utf-8")
    places = {text: float(y) for y, text in re.findall(r"<text x='[^']*' y='([^']*)'[^>]*>([^<]*)</text>", svg)}
    ticks = [y for text, y in places.items() if text.endswith(" %")]
    assert len(ticks) > 2 and min(ticks) - places["Propellant"] >= 12  # the height of the letters


@pytest.mark.parametrize("cost, wait", [(0.001, 1), (0.1, 10), (5, 30)])
def test_live_page_is_written_less_often_if_that_is_slow(tmp_path, monkeypatch, cost, wait):
    """At most 1 % of the time of the run, but there is news every half a minute."""
    page, clock = LivePage(tmp_path / "run.html", interval=1), Clock()
    page.tracker.clock = clock
    times = iter([0.0, cost])
    monkeypatch.setattr("mgalt_stops.monitoring.page.time.perf_counter", lambda: next(times))
    page._write("Running")
    assert page._next - clock.now == pytest.approx(wait)


def test_live_page_in_a_place_that_cannot_be_written_fails_before_the_run(tmp_path):
    (tmp_path / "file").write_text("")
    with pytest.raises(OSError):
        LivePage(tmp_path / "file" / "run.html")
