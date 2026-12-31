import json
import os

os.environ.setdefault("MPLBACKEND", "Agg")

import adapter  # noqa: E402  (the backend must be chosen first)
import missions  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402


@pytest.fixture(autouse=True)
def naps(monkeypatch):
    """Run from the repo root, without IPython and without the 10-15 s pauses.

    Yields the list of sleeps the code asked for.
    """
    monkeypatch.chdir(adapter.REPO_ROOT)
    return adapter.make_testable(monkeypatch)


@pytest.fixture(autouse=True)
def seed():
    np.random.seed(20201101)


@pytest.fixture(autouse=True)
def close_figures():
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
            with pytest.MonkeyPatch.context() as patch:
                patch.chdir(adapter.REPO_ROOT)
                cache[key] = adapter.build_mission(spec)
        return cache[key]

    return get
