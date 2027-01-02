"""An interactive page of a finished run, for the browser: the flight in motion, its equations, flybys and gaps.

Python calculates every number and writes them with the page into one file, which works without a connection.
``data`` collects the numbers. ``page.html``, ``page.css`` and ``page.js`` show them, and ``page`` puts all together.
"""

from mgalt_stops.viewer.page import open_viewer, write_viewer

__all__ = ["open_viewer", "write_viewer"]
