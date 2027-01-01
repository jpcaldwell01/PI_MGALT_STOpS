"""Shared by all tests: no windows, fixed random numbers, and missions that are built only once."""

import json
import os

os.environ.setdefault("MPLBACKEND", "Agg")

import adapter  # noqa: E402  (the backend must be chosen first)
import missions  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402


@pytest.fixture(autouse=True)
def seed():
    """The same state of numpy's global random numbers for every test."""
    np.random.seed(20201101)


@pytest.fixture(autouse=True)
def close_figures():
    """Figures take memory until they are closed."""
    yield
    import matplotlib.pyplot as plt

    plt.close("all")


@pytest.fixture(scope="session")
def mission():
    """mission(name or spec) -> Mission. Loaded once; copy it before changing it."""
    cache = {}

    def get(which):
        spec = missions.SPECS[which] if isinstance(which, str) else which
        key = json.dumps(spec, sort_keys=True)
        if key not in cache:
            cache[key] = adapter.build_mission(spec)
        return cache[key]

    return get
