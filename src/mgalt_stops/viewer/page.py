"""Writes the page."""

import html
import json
from importlib import resources
from pathlib import Path

from mgalt_stops import colors
from mgalt_stops.optimizer import RunResult
from mgalt_stops.viewer.data import describe_run


def write_viewer(result: RunResult, file: Path, seed: int | None = None) -> Path:
    """Write the page of a finished run and return its place. ``seed`` is only shown.

    One file without anything from outside, so it can be copied, sent and opened anywhere.
    """
    file = Path(file)
    file.parent.mkdir(parents=True, exist_ok=True)
    file.write_text(render(describe_run(result, seed)), encoding="utf-8")
    return file


def render(data: dict) -> str:
    """The page with the numbers of ``describe_run`` in it."""
    parts = {
        "title": html.escape(data["title"]),
        "colors": " ".join(
            f"--{name}: {getattr(colors, name.upper())};"
            for name in ("ink", "soft", "faint", "grid", "paper", "alarm", "sun")
        ),
        "style": _read("page.css"),
        "data": _as_json(data),
        "script": _read("page.js"),
    }
    page = _read("page.html")
    pieces = page.split("@@")  # text and names of parts take turns. Nothing that is filled in is searched again
    return "".join(parts[piece] if i % 2 else piece for i, piece in enumerate(pieces))


def _read(name):
    return resources.files("mgalt_stops.viewer").joinpath(name).read_text(encoding="utf-8")


def _as_json(data):
    """For a script element. There, only '<' could end it or start a comment."""
    return json.dumps(data, separators=(",", ":"), allow_nan=False).replace("<", "\\u003c")
