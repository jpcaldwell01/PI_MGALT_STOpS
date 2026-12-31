"""The surrogate island. The promises it shares with the other islands are in test_algorithms.py."""

import adapter
import numpy as np
import pytest

MISSIONS = ("indirect_1", "indirect_2", "indirect_5", "direct_2", "direct_2_onoff", "lt_indirect", "lt_direct")
MISSIONS += ("indirect_5_sides", "direct_2_sides")


def surrogate_mission(mission, name="indirect_2", islands=("SURROGATE",), migrations=0, **changes):
    return adapter.set_algorithms(mission(name), islands=islands, migrations=migrations, SURROGATE=changes)


@pytest.mark.parametrize("name", MISSIONS)
def test_repair_of_many_members_matches_the_repair_of_one(mission, name):
    m = surrogate_mission(mission, name)
    span = m.high - m.low
    members = m.low + span * np.random.uniform(-0.3, 1.3, (50, len(span)))
    members[:, 0] += np.random.choice([0, 4000], 50)  # some flights leave the planet table
    one_by_one, together = adapter.repaired(m, members)
    controls = [i for flyby in range(m.legs - 1) for i in m.control_indices(flyby)]
    np.testing.assert_allclose(
        np.delete(together, controls, axis=1), np.delete(one_by_one, controls, axis=1), rtol=0, atol=1e-6
    )
    for flyby in range(m.legs - 1):
        assert (np.linalg.norm(together[:, m.control_indices(flyby)], axis=1) <= 1 + 1e-9).all()


def test_candidates_are_valid(mission):
    m = surrogate_mission(mission, "indirect_5", Npop=20)
    candidates = adapter.surrogate_candidates(m, adapter.generate_population(m, "SURROGATE"), tries=5)
    assert candidates.shape == (100, len(m.low))
    assert (candidates >= m.low - 1e-6).all() and (candidates <= m.high + 1e-6).all()


@pytest.mark.parametrize("name", ["indirect_1", "direct_2", "lt_indirect"])
def test_steps_of_the_model_bring_the_arcs_together(mission, name):
    """The model has seen members around one start, and moves the best of them no further than it has seen.

    Longer steps are guesses, which the island may try but which do not always help.
    """
    m = surrogate_mission(mission, name, Npop=4)
    np.random.seed(3)
    start = adapter.generate_population(m, "SURROGATE")[:1]
    spread = 0.03 * (m.high - m.low)
    members = adapter.chained(m, start + spread * np.random.uniform(-1, 1, (1000, len(m.low))))
    costs = adapter.archive_members(m.problem.archive, m, members)
    before, after, predicted = adapter.surrogate_steps(m, members[np.argsort(costs)[:5]], reach=0.03)
    assert (predicted < before).all()
    assert (after < before).all()


def test_island_learns_from_the_other_islands(mission):
    m = surrogate_mission(mission, islands=("GA", "MBH", "SURROGATE"))
    adapter.run_island(m, "GA")
    seen = len(m.problem.archive)
    assert seen > 6
    adapter.run_island(m, "SURROGATE")
    assert len(m.problem.archive) > seen


def test_missions_without_the_island_keep_no_archive(mission):
    result, _ = adapter.run_with_progress(adapter.set_algorithms(mission("indirect_1"), islands=("GA",)))
    assert result.problem.archive is None


@pytest.mark.parametrize("changes", [{"model": False}, {"candidates": 1, "step_share": 0}, {"step_share": 1}])
@pytest.mark.parametrize("hidden", [(), (6,)])
def test_every_way_to_search_finds_better_members(mission, changes, hidden):
    m = surrogate_mission(mission, Npop=20, Ngen=6, hidden=hidden, **changes)
    result = adapter.run_island(m, "SURROGATE")
    assert result.evaluations == 20 * 7
    assert result.costs[0] < result.all_costs[:20].min()


def test_progress_shows_the_quality_of_the_model(mission):
    m = surrogate_mission(mission, "indirect_1", islands=("GA", "SURROGATE"), migrations=1, Npop=20, Ngen=5)
    result, events = adapter.run_with_progress(m)
    qualities = [e.model_quality for e in events if e.algorithm == "SURROGATE" and e.migration == 1]
    assert len(qualities) == 5 and all(-1 <= q <= 1 for q in qualities)
    np.testing.assert_array_equal(result.islands[1][1].model_quality, qualities)
    assert all(e.model_quality is None for e in events if e.algorithm == "GA")
    assert result.islands[1][0].model_quality is None


def test_progress_has_no_quality_without_a_model(mission):
    m = surrogate_mission(mission, "indirect_1", model=False)
    result, events = adapter.run_with_progress(m)
    assert all(e.model_quality is None for e in events)
    assert np.isnan(result.islands[0][0].model_quality).all()


@pytest.mark.parametrize("fails", [lambda i: True, lambda i: i % 3 == 0], ids=["all", "some"])
def test_failed_integrations_do_not_stop_the_search(mission, fails):
    m = surrogate_mission(mission, Npop=24, Ngen=3)
    with adapter.failing_integrations(fails):
        result = adapter.run_island(m, "SURROGATE")
    assert result.evaluations == 24 * 4
    assert np.isfinite(result.members).all()
    assert result.costs[0] == result.all_costs.min()


def test_island_respects_pruned_limits(mission):
    m = surrogate_mission(mission, Npop=20)
    gene = m.tof_index(0)
    adapter.set_pruned_limits(m, gene, 700, 720)
    result = adapter.run_island(m, "SURROGATE")
    assert (result.members[:, gene] >= 700).all() and (result.members[:, gene] <= 720).all()


@pytest.mark.parametrize(
    "changes",
    [{"Npop": 3}, {"candidates": 0}, {"epochs": 0}, {"examples": 0}, {"step_share": 1.5}, {"hidden": (8, 0)}],
)
def test_options_that_cannot_work_are_rejected(mission, changes):
    with pytest.raises(ValueError, match="SURROGATE"):
        surrogate_mission(mission, **changes)
