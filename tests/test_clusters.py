"""Clusters of dates for the pruning. scikit-learn's DBSCAN is the reference."""

import json
import subprocess
import sys

import adapter
import numpy as np
import pytest
from sklearn.cluster import DBSCAN


def assert_same_as_reference(points):
    found = adapter.find_clusters(points, 7.5, 10)
    np.testing.assert_array_equal(found, DBSCAN(eps=7.5, min_samples=10).fit(points).labels_)
    return found


@pytest.mark.parametrize("dimensions", [2, 3, 6])
@pytest.mark.parametrize("kind", ["even", "groups", "equal points", "distances at the limit", "one place"])
def test_clusters_are_those_of_dbscan(kind, dimensions):
    """Also for points between two clusters, which belong to the one that comes first."""
    numbers = set()
    for _ in range(40):
        count = np.random.randint(12, 300)
        if kind == "even":
            points = np.random.uniform(0, np.random.choice([15, 30, 60]), (count, dimensions))
        elif kind == "groups":
            centres = np.random.uniform(0, 40, (4, dimensions))
            points = centres[np.random.randint(4, size=count)] + np.random.normal(0, 3, (count, dimensions))
        elif kind == "equal points":
            places = np.random.uniform(0, 50, (count // 5, dimensions))
            points = places[np.random.randint(len(places), size=count)]
        elif kind == "distances at the limit":  # of 7.5, along the axes and as 4.5 and 6 on two of them
            points = np.random.randint(0, 9 // dimensions + 1, (count, dimensions)) * np.where(
                np.arange(dimensions) % 2, 4.5, 6
            )
            points[::2] = np.random.randint(0, 15 // dimensions + 1, points[::2].shape) * 3.75
        else:
            points = np.full((count, dimensions), 3.0)
        numbers.add(assert_same_as_reference(points + 2459000.5).max() + 1)
    assert max(numbers) >= 1


def test_groups_that_only_differ_in_the_last_dimension():
    """The search parts points by the widest dimension, whichever that is."""
    points = np.random.normal(0, 2, (400, 3))
    points[::2, 2] += 100
    assert assert_same_as_reference(points).max() == 1


@pytest.mark.parametrize("name", ["indirect_2", "direct_2", "indirect_5"])
def test_clusters_of_the_dates_of_a_search(mission, monkeypatch, name):
    """Every member that DE has tried, as the pruning gets them."""
    seen = []

    def watched(points, *limits):
        seen.append(points)
        assert limits == (7.5, 10)
        return adapter.find_clusters(points, *limits)

    monkeypatch.setattr("mgalt_stops.islands.pruning.find_clusters", watched)
    m = adapter.set_algorithms(mission(name), islands=("DE",), migrations=1, DE={"Npop": 75, "Ngen": 20})
    m.config.cluster_pruning = True
    adapter.run_logged(m)
    assert [len(points) for points in seen] == [75 * 20]
    assert_same_as_reference(seen[0])


@pytest.mark.parametrize("size, counts", [(19, False), (21, True)])
def test_a_cluster_needs_a_tenth_of_the_members(mission, size, counts):
    """200 members on a line, far apart but for the first ``size``."""
    m = adapter.set_algorithms(mission("indirect_1"), migrations=1)
    space = m.problem.space
    columns = space.layout.dates[: m.legs + 1]
    dates = space.low[columns] + 20.0 * np.arange(200)[:, None]
    dates[:size] = space.low[columns] + 3 + 0.01 * np.arange(size)[:, None]
    adapter.prune_to_clusters(m.problem, dates)
    assert m.problem.clusters_found == counts
    first = space.pruned_low[columns] - space.low[columns]
    assert first == pytest.approx(3) if counts else (space.pruned_low[columns] <= space.low[columns]).all()


@pytest.mark.skipif(sys.platform != "linux", reason="measures the memory as Linux reports it")
@pytest.mark.parametrize("places", [81_000, 500])
def test_memory_for_the_points_of_a_long_run(places):
    """81,000 points close together, all different or mostly equal. A list of their neighbours would take 50 GB."""
    script = f"""
import json, resource
import numpy as np
from mgalt_stops.numerics.clusters import find_clusters
find_clusters(np.random.uniform(0, 4, (100, 3)), 7.5, 10)
points = np.random.uniform(0, 4, ({places}, 3))[np.arange(81_000) % {places}]
before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
clusters = find_clusters(points, 7.5, 10)
after = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
print(json.dumps([(after - before) / 1024, int(clusters.min()), int(clusters.max())]))
"""
    run = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, check=True)
    megabytes, lowest, highest = json.loads(run.stdout)
    assert megabytes < 100
    assert lowest == highest == 0
