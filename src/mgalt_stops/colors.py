"""Colors and words that the figures and the live page share. Nothing here needs Matplotlib.

Any two of the seven colors of ``SERIES`` are easy to tell apart, also for people who are color-blind, and neighbours
differ in lightness too, for prints without color. No figure relies on color alone: legs are numbered by their planets,
and islands have names or markers.
"""

INK = "#191919"  # text
SOFT = "#666666"  # labels of the axes
FAINT = "#a8a8a8"  # planet orbits
GRID = "#e7e7e7"
PAPER = "#ffffff"
ALARM = "#dc3c3d"  # only for arcs that do not meet
SUN = "#f2c200"
SERIES = ("#127eee", "#3c1599", "#20c45f", "#bc378d", "#cc9ce1", "#61721c", "#6b1f16")

ISLANDS = {
    "DE": SERIES[0],
    "GA": SERIES[1],
    "PSO": SERIES[2],
    "LM": SERIES[3],
    "MBH": SERIES[4],
    "SURROGATE": SERIES[5],
    "GENERATIVE": SERIES[6],
}


def leg_color(leg):
    """Color of a leg, counted from 0. The eighth leg has the color of the first one again."""
    return SERIES[leg % len(SERIES)]


def short_number(value):
    """At most three digits, as people write them: 0.25, 1,270, 2.3e-08."""
    if value == 0 or 0.01 <= abs(value) < 99999.5:
        return f"{value:,.0f}" if abs(value) >= 99.95 else f"{value:.3g}"
    return f"{value:.2g}"
