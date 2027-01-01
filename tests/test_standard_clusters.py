"""The clusters of ``benchmarks/standard/clusters.py`` against DBSCAN of scikit-learn."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "benchmarks" / "standard"))
import clusters  # noqa: E402


def gathered(rng, columns, count):
    """Dates in days: half of them around a few places, the others anywhere."""
    width = rng.uniform(5, 200, columns)
    dates = rng.uniform(0, width, (count, columns))
    places = rng.uniform(0, width, (3, columns))[rng.integers(0, 3, count // 2)]
    dates[: count // 2] = places + rng.normal(0, rng.uniform(0.01, 8), places.shape)
    return dates + np.r_[2459000, np.zeros(columns - 1)]


@pytest.mark.parametrize("columns", [1, 2, 3, 4, 6])
@pytest.mark.parametrize("kind", ["different", "repeated", "exactly at the radius"])
def test_ways_without_a_list_of_pairs_find_the_labels_of_scikit_learn(columns, kind):
    rng = np.random.default_rng([columns, len(kind)])
    for _ in range(8):
        dates = gathered(rng, columns, 400)
        if kind == "repeated":
            dates = dates[rng.integers(0, len(dates), len(dates))]
        if kind == "exactly at the radius":
            dates = np.round(dates / 2.5) * 2.5
        expected = clusters.all_pairs(dates)
        np.testing.assert_array_equal(clusters.grid(dates), expected)
        np.testing.assert_array_equal(clusters.widest_first(dates), expected)


def test_the_grid_finds_no_cluster_among_few_members():
    assert list(clusters.grid(np.array([[2459000.0, 700.0]] * 9))) == [-1] * 9
    assert list(clusters.grid(np.array([[2459000.0, 700.0]] * 10))) == [0] * 10
