"""Windows for the figures, small enough for the screen."""

import logging
from functools import partial

import matplotlib.pyplot as plt

log = logging.getLogger(__name__)

# Room for the title and the buttons of a window, and for Tk, which does not know it, also for the task bar.
# In the units of the desktop: a screen that is set to 150 % has 1.5 pixels for each
QT_MARGIN = 20, 80
TK_MARGIN = 20, 130
CASCADE = 30  # from the left edge of one window to that of the next [pixels]


def window_maker():
    """A function like ``matplotlib.pyplot.figure`` that also takes ``name``, the title of the window.

    A figure that is larger than the screen gets fewer dots per inch. So it looks the same, only smaller.
    """
    return partial(_open, free_screen())


def _open(free, name, figsize, **options):
    dpi = plt.rcParams["figure.dpi"]
    if free is not None:
        dpi = min(dpi, *(room / inches for room, inches in zip(free, figsize, strict=True)))
    figure = plt.figure(figsize=figsize, dpi=dpi, **options)
    figure.canvas.manager.set_window_title(name)
    if free is not None:
        _move_to_top(figure)
    return figure


def _move_to_top(figure):
    """Put a window of Tk at the top of the screen. Windows would open some so low that their buttons are hidden."""
    window = getattr(figure.canvas.manager, "window", None)
    if not hasattr(window, "wm_geometry"):
        return  # Qt finds a place where the window fits
    try:
        width = (figure.get_figwidth() * figure.dpi + TK_MARGIN[0]) * _scale(window)  # with the frame
        room = max(0, int(window.winfo_screenwidth() - width))
        window.wm_geometry(f"+{min(CASCADE * (len(plt.get_fignums()) - 1), room)}+0")
    except Exception as error:  # every toolkit has its own. The plots matter more than their place
        log.debug("The window could not be moved: %r", error)


def _scale(window):
    """Pixels for each unit of the desktop."""
    return window.winfo_fpixels("1i") / 96


def free_screen() -> tuple[float, float] | None:
    """Width and height that a figure can have, in the units of the desktop. None if that is not known.

    Only the toolkits Tk and Qt are asked, which Matplotlib uses nearly everywhere.
    """
    probe = plt.figure()  # never shown, but only a window knows its screen
    try:
        window = getattr(probe.canvas.manager, "window", None)
        if hasattr(window, "winfo_screenheight"):
            scale = _scale(window)
            size, margin = (window.winfo_screenwidth() / scale, window.winfo_screenheight() / scale), TK_MARGIN
        elif hasattr(window, "screen"):
            screen = window.screen().availableGeometry()
            size, margin = (screen.width(), screen.height()), QT_MARGIN
        else:
            return None
        free = size[0] - margin[0], size[1] - margin[1]
        return free if min(free) > 200 else None  # less is no screen that somebody looks at
    except Exception as error:  # every toolkit has its own. The plots matter more than their size
        log.debug("The size of the screen is not known: %r", error)
        return None
    finally:
        plt.close(probe)
