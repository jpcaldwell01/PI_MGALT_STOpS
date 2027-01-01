"""One line in the terminal that always shows the state of the run.

It goes back to the start of the line and writes over it, and uses nothing but plain characters. So it works in every
terminal that people use, also on Windows, over SSH and in tmux.
"""

import os
import sys
from typing import TextIO

from mgalt_stops.monitoring.monitor import Monitor
from mgalt_stops.monitoring.tracker import time_left_text
from mgalt_stops.progress import short_score

INTERVAL = 0.2  # between two updates [s]
BAR = 16  # characters
USUAL_WIDTH = 80  # if the terminal does not know


def can_rewrite_lines(stream: TextIO) -> bool:
    """Whether the stream is a terminal, and not a file, a pipe or a very simple terminal."""
    try:
        return stream.isatty() and os.environ.get("TERM") != "dumb"
    except (AttributeError, ValueError):  # not a real stream, or closed
        return False


class TerminalView(Monitor):
    """Give it to ``optimize`` as ``on_progress``, and to ``logging.basicConfig`` as ``stream``: then the messages of
    the log appear above the line."""

    def __init__(self, stream: TextIO | None = None, interval: float = INTERVAL):
        super().__init__()
        self.stream = sys.stderr if stream is None else stream
        self.interval = interval
        self.line = ""  # what is there now
        self._shown = -float("inf")
        self._part = None

    def show(self):
        """Draw the line again, if the island or its phase is new or the last time is long enough ago."""
        latest, now = self.tracker.latest, self.tracker.now
        part = latest.migration, latest.island, latest.phase
        if part == self._part and now - self._shown < self.interval:
            return
        self._part, self._shown = part, now
        self._draw(status_line(self.tracker, self._width() - 1))  # a full line would start a new one on some terminals

    def close(self, stopped):
        """Keep the line if the run was stopped, as the last news. Else the report says more."""
        if stopped and self.line:
            self.stream.write("\n")
            self.line = ""
        self._draw("")

    def write(self, text: str) -> int:
        """Write something above the line. It has to end with a new line."""
        line = self.line
        self._draw("")
        self.stream.write(text)
        self._draw(line)
        return len(text)

    def flush(self):
        """``logging`` calls this after every message."""
        self.stream.flush()

    def _draw(self, line):
        """Replace what is in the line, and cover the rest of a longer one.

        Never writes more than fits, as the terminal may have become narrower since the last time.
        """
        room = self._width() - 1
        line = line[:room]
        if line != self.line:
            self.stream.write("\r" + line.ljust(min(len(self.line), room)) + ("" if line else "\r"))
            self.stream.flush()
            self.line = line

    def _width(self):
        """Width of the terminal [characters]."""
        try:
            return os.get_terminal_size(self.stream.fileno()).columns or USUAL_WIDTH
        except (OSError, ValueError, AttributeError):
            return USUAL_WIDTH


def status_line(tracker, width: int) -> str:
    """As much of the state as there is room for."""
    latest, share = tracker.latest, tracker.share
    done = round(BAR * share)
    place = f"round {latest.migration}/{latest.migrations}  {latest.algorithm}"
    if latest.phase != "generation":  # nearly all of them, so it only takes room
        place += f" {latest.phase}"
    if tracker.second_stage:
        place = "second stage"
    best = f"best cost {short_score(tracker.goal, tracker.score)}"
    if tracker.goal == "propellant" and tracker.score < 1:
        best = f"best {short_score(tracker.goal, tracker.score)} burned"
    left, rate, quality = time_left_text(tracker), tracker.rate, tracker.model_quality
    parts = {  # the last ones to go come first in ``importance``
        "bar": f"[{'#' * done}{'-' * (BAR - done)}]",
        "share": f"{100 * share:3.0f}%",
        "place": f"{place} {latest.step}/{latest.steps}",
        "best": f"{best}, {'closed' if tracker.closed else 'not closed'}",
        "left": f"{left.replace('second stage', 'stage 2')} left" if left else "",
        "rate": "" if rate is None else f"{rate:,.0f} evaluations/s",
        "quality": "" if quality is None else f"model {quality:.2f}",
    }
    importance = ["share", "best", "left", "place", "rate", "bar", "quality"]
    kept = []
    for name in importance:
        if parts[name] and len("  ".join(parts[n] for n in [*kept, name])) <= width:
            kept.append(name)
    return "  ".join(parts[name] for name in parts if name in kept)
