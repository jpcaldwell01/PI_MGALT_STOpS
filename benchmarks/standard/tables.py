"""Tables in Markdown, and medians with their spread."""

import numpy as np


def markdown(header, rows):
    """The first column is text, the others are numbers aligned to the right."""
    lines = [header, ["---"] + ["---:"] * (len(header) - 1), *rows]
    return "\n".join("| " + " | ".join(str(cell) for cell in line) + " |" for line in lines)


def spread(values, form="{:.3g}"):
    """Median and, in brackets, the quartiles of all finite values."""
    values = np.array([value for value in values if value is not None and np.isfinite(value)], float)
    if len(values) == 0:
        return "-"
    low, middle, high = np.percentile(values, [25, 50, 75])
    return f"{form.format(middle)} ({form.format(low)} to {form.format(high)})"
