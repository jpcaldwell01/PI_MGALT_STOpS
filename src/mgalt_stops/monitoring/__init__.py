"""Follow a run while it works: ``TerminalView`` in the terminal, ``LivePage`` in a browser.

Both are functions for ``on_progress`` of ``optimize``, and context managers that finish cleanly::

    with LivePage("run.html") as page:
        result = optimize(mission, on_progress=combine(log_progress, page))
        page.finish(result)

They only read what the run tells them, so the result is the same with and without them. If one fails, it says so once,
and the run goes on without it.
"""

from mgalt_stops.monitoring.monitor import Monitor, combine
from mgalt_stops.monitoring.page import LivePage
from mgalt_stops.monitoring.terminal import TerminalView, can_rewrite_lines

__all__ = ["LivePage", "Monitor", "TerminalView", "can_rewrite_lines", "combine"]
