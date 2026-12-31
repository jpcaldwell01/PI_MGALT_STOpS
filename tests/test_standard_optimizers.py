"""The islands on plain functions, as the benchmark ``optimizers.py`` runs them. Only whether that still works."""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "benchmarks" / "standard"))

import optimizers  # noqa: E402
import plain_functions  # noqa: E402

LOW, HIGH = np.array([-5.0, 0.0, -5.0, 1.0]), np.array([5.0, 1.0, 0.0, 9.0])
PLACE = np.array([1.2, 0.3, -4.0, 6.0])  # of the lowest value, which is 0
BUDGET = 600


def bowl(x):
    assert np.all((x >= LOW) & (x <= HIGH))
    return np.sum(((x - PLACE) / (HIGH - LOW)) ** 2)


@pytest.mark.parametrize("algorithms", [*[(name,) for name in plain_functions.ISLANDS], ("DE", "GA", "PSO", "MBH")])
def test_islands_minimize_a_plain_function(algorithms):
    function = plain_functions.Counted(bowl, BUDGET, checkpoints=(BUDGET,))
    plain_functions.search(function, LOW, HIGH, algorithms, BUDGET, np.random.default_rng(1))
    assert function.calls == BUDGET
    assert function.history[BUDGET] == function.lowest == bowl(function.place)
    anywhere = np.random.default_rng(2).uniform(LOW, HIGH, (1000, len(LOW)))
    assert function.lowest < 0.2 * np.mean([bowl(x) for x in anywhere])


@pytest.mark.skipif(importlib.util.find_spec("cocoex") is None, reason="needs the extra 'benchmarks'")
@pytest.mark.parametrize("method", optimizers.METHODS)
def test_a_run_on_a_function_of_coco(method):
    result = optimizers.run_one(100, (5, 1, 1, method))
    assert 0 <= result["gap"] <= result["early"]
