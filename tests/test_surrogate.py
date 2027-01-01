"""The surrogate island. The promises it shares with the other islands are in test_algorithms.py."""

import adapter
import numpy as np
import pytest


def surrogate_mission(mission, name="indirect_1", islands=("SURROGATE",), migrations=0, **changes):
    return adapter.set_algorithms(mission(name), islands=islands, migrations=migrations, SURROGATE=changes)


def pretend_late_launches_close(m, count=60):
    """Descents that end at a lower cost for a later launch, whatever the rest."""
    starts = adapter.generate_population(adapter.set_algorithms(m, islands=("LM",), LM={"Npop": count}), "LM")[:count]
    share = (starts[:, 0] - m.low[0]) / (m.high - m.low)[0]
    adapter.add_experience(m, starts, starts, 10 ** (6 - 6 * share))


@pytest.mark.parametrize("hidden", [(), (16,)], ids=["linear", "network"])
@pytest.mark.parametrize("name", ["indirect_1", "direct_2_onoff", "lt_direct"])
def test_searches_start_where_the_model_expects_low_costs(mission, name, hidden):
    m = surrogate_mission(mission, name, candidates=5, pool=100, unguided=0.0, hidden=hidden, epochs=40)

    def launches():
        return (adapter.new_starts(m, "SURROGATE", 4)[:, 0] - m.low[0]) / (m.high - m.low)[0]

    assert 0.3 < launches().mean() < 0.7  # nothing to learn from yet
    pretend_late_launches_close(m)
    assert launches().min() > 0.6


def test_some_searches_start_without_the_model(mission):
    m = surrogate_mission(mission, candidates=5, pool=100, unguided=1.0, hidden=())
    pretend_late_launches_close(m)
    launches = (adapter.new_starts(m, "SURROGATE", 4)[:, 0] - m.low[0]) / (m.high - m.low)[0]
    assert 0.3 < launches.mean() < 0.7


def test_model_learns_from_the_other_islands_that_follow_derivatives(mission):
    m = surrogate_mission(mission, islands=("LM", "GA", "SURROGATE"), Npop=2, Ngen=5)
    adapter.run_island(m, "GA")
    assert len(adapter.experience(m)[2]) == 0
    adapter.run_island(m, "LM")
    starts, ends, costs = adapter.experience(m)
    assert len(starts) == len(ends) == len(costs) > 0
    for start, end, cost in zip(starts, ends, costs, strict=True):
        assert adapter.evaluate(m, end).cost == pytest.approx(cost)
        assert adapter.evaluate(m, start).cost >= cost * (1 - 1e-9)


def test_missions_without_learning_islands_keep_no_experience(mission):
    result, _ = adapter.run_with_progress(adapter.set_algorithms(mission("indirect_1"), islands=("LM",)))
    assert result.problem.experience is None


def test_progress_shows_the_quality_of_the_model(mission):
    """It is known from the second time on that the model learns, as the order of ends that it had not seen."""
    m = surrogate_mission(mission, islands=("LM", "SURROGATE"), Npop=10, Ngen=60, patience=1, hidden=())
    result, events = adapter.run_with_progress(m)
    qualities = [e.model_quality for e in events if e.algorithm == "SURROGATE"]
    known = [q for q in qualities if q is not None]
    assert qualities[0] is None and known and all(-1 <= q <= 1 for q in known)
    np.testing.assert_array_equal(result.islands[0][1].model_quality, np.array(qualities, dtype=float))
    assert all(e.model_quality is None for e in events if e.algorithm == "LM")
    assert result.islands[0][0].model_quality is None


def test_island_closes_the_gaps(mission):
    m = surrogate_mission(mission, Npop=10, Ngen=60, candidates=10, pool=50, patience=6)
    assert adapter.run_island(m, "SURROGATE").costs[0] < 1


def test_failed_integrations_do_not_stop_the_learning(mission):
    m = surrogate_mission(mission, Npop=10, Ngen=40, patience=1)
    with adapter.failing_integrations(lambda i: i % 3 == 0):
        result = adapter.run_island(m, "SURROGATE")
    assert np.isfinite(result.members).all()
    assert len(adapter.experience(m)[2]) > 40


@pytest.mark.parametrize(
    "predicted, costs, expected",
    [([1, 2, 3], [10, 20, 1e9], 1), ([3, 2, 1], [1, 2, 3], -1), ([1, 1, 1], [1, 2, 3], 0), ([1], [1], 0)],
)
def test_rank_correlation(predicted, costs, expected):
    assert adapter.rank_correlation(np.array(predicted), np.array(costs)) == pytest.approx(expected)


@pytest.mark.parametrize(
    "changes",
    [{"Npop": 0}, {"pool": 1}, {"epochs": 0}, {"copies": 0}, {"unguided": 1.5}, {"hidden": (8, 0)}, {"damping": 0}],
)
def test_options_that_cannot_work_are_rejected(mission, changes):
    with pytest.raises(ValueError, match="SURROGATE"):
        surrogate_mission(mission, **changes)
