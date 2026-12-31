"""Island model: keeping, choosing and sharing solutions."""
import adapter
import numpy as np
import pytest


def island(n, share, connections=None):
    return adapter.island_settings(["GA"] * n, 1, share, connections)


def population(first, n=6, genes=4):
    return first + np.arange(n)[:, None] + np.zeros(genes)


def share_from(opts, costs_per_island):
    """Each island selects from members whose genes equal 100*island + rank of generation."""
    selected = adapter.empty_shared_list(opts)
    for i, costs in enumerate(costs_per_island):
        selected = adapter.select_for_sharing(opts, costs, population(100.0 * i, len(costs)), selected, i, 0)
    return selected


def test_update_best_keeps_the_lowest_costs_with_their_members():
    members = population(10)
    costs, kept = adapter.update_best([5, 3, 9, 1, 7, 8], members, [4, 2, 6], population(0, 3))
    order = np.argsort(costs)
    np.testing.assert_array_equal(costs[order], [1, 2, 3])
    np.testing.assert_array_equal(kept[order][:, 0], [13, 1, 11])


def test_update_best_ignores_worse_and_repeated_costs():
    costs, kept = adapter.update_best([2, 2, 9], population(10, 3), [2, 1], population(0, 2))
    np.testing.assert_array_equal(costs, [2, 1])
    np.testing.assert_array_equal(kept[:, 0], [0, 1])


def test_selection_shares_the_best_members_in_order():
    selected = share_from(island(1, 3), [[5, 3, 9, 1, 7, 8]])
    costs, members = adapter.shared_solutions(selected, 0, 0)
    np.testing.assert_array_equal(costs, [1, 3, 5])
    np.testing.assert_array_equal(members[:, 0], [3, 1, 0])


def test_receiving_island_gets_the_best_of_all_islands():
    opts = island(3, 3)
    selected = share_from(opts, [[5, 3, 9, 6], [4, 30, 20, 10], [8, 1, 7, 2]])
    received = adapter.receive_shared(opts, selected, 0, 1, population(1000))
    np.testing.assert_array_equal(received[:3, 0], [201, 203, 1])       # costs 1, 2, 3
    np.testing.assert_array_equal(received[3:], population(1000)[3:])   # the rest of the population stays


def test_first_migration_without_shared_solutions_changes_nothing():
    opts = island(1, 3)
    selected = adapter.empty_shared_list(opts)
    np.testing.assert_array_equal(adapter.receive_shared(opts, selected, 0, 0, population(1)), population(1))


@pytest.mark.xfail(strict=True, reason="ISL_modReplacement.py:62 sizes the shared list by a row of the connection matrix "
                                       "instead of the island's column, so all-zero members with cost 0 are shared first")
def test_only_connected_islands_share():
    connections = ((1, 1, 1), (1, 1, 1), (0, 1, 1))     # (giver, receiver): island 2 does not give to island 0
    opts = island(3, 3, connections)
    selected = share_from(opts, [[5, 3, 9, 6], [4, 30, 20, 10], [8, 1, 7, 2]])
    received = adapter.receive_shared(opts, selected, 0, 0, population(1000))
    np.testing.assert_array_equal(received[:3, 0], [1, 100, 0])         # costs 3, 4, 5


@pytest.mark.xfail(strict=True, raises=IndexError, reason="ISL_modReplacement.py:108 tests s_s > Npop instead of s_s >= Npop")
def test_population_smaller_than_the_number_of_shared_solutions():
    opts = island(2, 4)
    selected = share_from(opts, [[5, 3, 9, 6], [4, 30, 20, 10]])
    received = adapter.receive_shared(opts, selected, 0, 0, population(1000, 2))
    np.testing.assert_array_equal(received[:, 0], [1, 100])


@pytest.mark.xfail(strict=True, raises=TypeError, reason="ISL_modSelection.py:58 assigns into sel_opt, a tuple in every preset")
def test_preset_with_more_shared_solutions_than_members():
    opts = adapter.island_options("2M-all")
    selected = adapter.empty_shared_list(opts)
    selected = adapter.select_for_sharing(opts, [5, 3, 9], population(0, 3), selected, 0, 0)
    np.testing.assert_array_equal(adapter.shared_solutions(selected, 0, 0)[0], [3, 5, 9])
