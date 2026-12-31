"""Random numbers. Every function takes a ``numpy.random.Generator``."""


def random_int(rng, low, high):
    """Whole number from low to high, both included."""
    return round(low - 0.5 + (high - low + 1) * rng.random())


def random_float(rng, low, high, size=None):
    """Numbers from low to high, which can be arrays of ``size``."""
    return low + (high - low) * rng.random(size)
