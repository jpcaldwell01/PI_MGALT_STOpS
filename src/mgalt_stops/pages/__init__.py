"""Pages for the browser that come with the package, and the way to open them."""

import os
import sys
import webbrowser
from pathlib import Path

REPOSITORY_MAP = Path(__file__).with_name("repository_map.html")  # made by tools/repository_map


def open_page(file: Path) -> bool:
    """Show a page in the browser. Returns whether that was possible: without a display it is not."""
    has_display = sys.platform in ("win32", "darwin") or os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY")
    if not has_display:  # otherwise a browser for text could take over the terminal
        return False
    try:
        return webbrowser.open(file.resolve().as_uri())
    except (webbrowser.Error, OSError):
        return False
