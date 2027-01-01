"""The Levenberg-Marquardt island. The promises it shares with the other islands are in test_algorithms.py."""

import adapter
import numpy as np
import pytest

MISSIONS = ("indirect_1", "indirect_2", "indirect_5", "direct_1", "direct_2", "direct_2_onoff", "direct_2_sides")
MISSIONS += ("indirect_2_solar", "lt_indirect", "lt_direct", "lt_direct_onoff", "lt_direct_solar")


def lm_mission(mission, name="indirect_2", islands=("LM",), migrations=0, **changes):
    return adapter.set_algorithms(mission(name), islands=islands, migrations=migrations, LM=changes)


# ---- Derivatives ------------------------------------------------------------------------ #


def one_by_one(m, member, free):
    """Derivatives of the gaps by differences, one variable at a time. Dates only move forward, as in the island."""
    slopes = np.zeros((4 * m.legs, len(member)))
    dates = [0, *(m.tof_index(leg) for leg in range(m.legs))]
    for gene in np.flatnonzero(free):
        size = 0.25 if gene in dates else 1e-5 * (m.high - m.low)[gene]
        pair = np.array([member, member])
        pair[0, gene] += size
        pair[1, gene] -= 0 if gene in dates else size
        for leg in range(1, m.legs):
            pair[:, m.departure_index(leg)] = pair[:, m.departure_index(leg - 1)] + pair[:, m.tof_index(leg - 1)]
        ends = adapter.gaps_of(m, pair)
        slopes[:, gene] = (ends[0] - ends[1]) / (pair[0, gene] - pair[1, gene])
    return slopes


@pytest.mark.parametrize("name", MISSIONS)
def test_derivatives_for_groups_of_variables_match_those_for_one_at_a_time(mission, name):
    m = lm_mission(mission, name)
    members = adapter.generate_population(m, "LM")[:2]
    inside = (m.low + m.high) / 2
    members = adapter.chained(m, inside + 0.5 * (members - inside))  # away from the limits and the circle
    members[:, adapter.switches(m)] = np.round(members[:, adapter.switches(m)])
    slopes, evaluations, free, members = adapter.lm_slopes(m, members)
    assert evaluations <= len(members) * free.sum()
    ranges = m.high - m.low
    for found, member in zip(slopes, members, strict=True):
        expected = one_by_one(m, member, free) * ranges
        # With solar power the steering changes the mass, which the groups leave out
        tolerance = 0.1 if name == "indirect_2_solar" else 5e-3
        np.testing.assert_allclose(found * ranges * free, expected, rtol=0, atol=tolerance * abs(expected).max())


def test_derivatives_cost_no_more_for_more_legs(mission):
    counts = [
        adapter.lm_slopes(m := lm_mission(mission, n), adapter.generate_population(m, "LM")[:1])[1]
        for n in ("indirect_1", "indirect_2", "indirect_5")
    ]
    assert counts == [5, 9, 12]  # one for each flight time, the rest stays the same


def test_switches_are_not_among_the_variables(mission):
    m = lm_mission(mission, "direct_2_sides")
    _, _, free, _ = adapter.lm_slopes(m, adapter.generate_population(m, "LM")[:1])
    fixed = {*adapter.switches(m), m.departure_index(1)}
    assert set(np.flatnonzero(~free)) == fixed


# ---- Steps ------------------------------------------------------------------------------- #


def test_step_is_the_solution_of_the_damped_equations():
    """That of the notes of Madsen, Nielsen and Tingleff: (J^T J + damping) dx = -J^T g."""
    rng = np.random.default_rng(1)
    gaps, slopes = rng.normal(size=3), rng.normal(size=(3, 5))
    change, predicted = adapter.lm_step(np.full(5, 0.5), 0.01 * gaps, slopes, 0.1)
    expected = np.linalg.solve(slopes.T @ slopes + 0.1 * np.eye(5), -slopes.T @ (0.01 * gaps))
    np.testing.assert_allclose(change, expected, rtol=1e-9)
    after = np.sum((0.01 * gaps + slopes @ expected) ** 2)
    assert predicted == pytest.approx(np.sum((0.01 * gaps) ** 2) - after, rel=1e-9)


def test_step_stays_inside_and_lets_the_other_variables_make_up_for_it():
    """The gap x + y - 1.5 from x = 0.9, y = 0.1: x can only do 0.1 of the missing 0.5."""
    change, predicted = adapter.lm_step([0.9, 0.1], [-0.5], [[1, 1]], 1e-12)
    np.testing.assert_allclose(change, [0.1, 0.4], atol=1e-9)
    assert predicted == pytest.approx(0.25)
    # Both limits in the way: as far as possible
    np.testing.assert_allclose(adapter.lm_step([0.9, 0.1], [-5], [[1, 1]], 1e-12)[0], [0.1, 0.9], atol=1e-9)


def test_more_damping_means_shorter_steps():
    lengths = [
        np.linalg.norm(adapter.lm_step([0.5, 0.5], [0.1, 0.2], [[1, 0.5], [0, 1]], damping)[0])
        for damping in (0.01, 1, 100)
    ]
    assert lengths[0] > 1.5 * lengths[1] > 30 * lengths[2] > 0


@pytest.mark.filterwarnings("error")  # nobody can do anything about the large numbers
@pytest.mark.parametrize("size", [1, 1e150, 1e200])
def test_step_of_equal_gaps_without_damping(size):
    """Equal rows make the equations singular. Failed integrations can lead to them, and to very large derivatives."""
    change, _ = adapter.lm_step([0.5, 0.5, 0.5], [0.1, 0.1], size * np.ones((2, 3)), 0)
    np.testing.assert_allclose(change, -0.1 / 3 / size, atol=1e-12)


def test_step_without_derivatives_goes_nowhere():
    change, predicted = adapter.lm_step([0.5, 0.5], [0, 0], np.zeros((2, 2)), 0)
    assert (change == 0).all() and predicted == 0


# ---- Searches ------------------------------------------------------------------------------ #


@pytest.mark.parametrize("name", ["indirect_1", "direct_2", "direct_2_flow", "lt_indirect", "lt_direct_onoff"])
def test_island_closes_the_gaps(mission, name):
    """Cost 1 is an error within the tolerances. The flight time keeps the cost of lt_indirect above 1."""
    m = lm_mission(mission, name, Npop=20, Ngen=150 if name == "indirect_1" else 60, candidates=10)
    result = adapter.run_island(m, "LM")
    assert result.costs[0] < {"lt_indirect": 5}.get(name, 1)
    member = result.members[0]
    assert (member >= m.low - 1e-9).all() and (member <= m.high + 1e-9).all()


def test_steps_start_from_what_other_islands_found(mission):
    """The best shared member is among the first candidates, and the search gets further than it."""
    m = lm_mission(mission, islands=("GA", "LM"), migrations=1, Npop=2, Ngen=40, candidates=2)
    selected = adapter.empty_selection(m)
    shared = adapter.run_island(m, "GA", selected, 0)
    found = adapter.run_island(m, "LM", selected, 1)
    assert np.isclose(found.all_costs[:4], shared.costs[0], rtol=1e-9).any()
    assert found.costs[0] < shared.costs[0]


def test_search_ends_when_the_cost_is_good_enough(mission):
    """Then each step is the start of a new search, from the best of its candidates."""
    m = lm_mission(mission, "indirect_1", Npop=2, Ngen=3, candidates=4, good_enough=1e30)
    result = adapter.run_island(m, "LM")
    assert len(result.all_costs) == 2 * 4 + 3 * (2 + 2 * 4)
    assert len(result.costs) == 2 * (3 + 1)


def test_search_hops_from_its_best_member(mission):
    """With hops that do not move: it goes on from the best end so far, and starts anew after 3 without a better one."""
    m = lm_mission(mission, "indirect_1", Npop=1, candidates=1, hops=3, hop_size=0.0)
    members = adapter.generate_population(lm_mission(mission, "indirect_1", Npop=10, candidates=1), "LM")
    costs = [adapter.evaluate(m, member).cost for member in members]
    best, good, *bad = members[np.argsort(costs)][[0, 5, 6, 7, 8, 9]]  # clearly better than ``good``

    states = adapter.lm_after_descents(m, [good, bad[0], bad[1], best, bad[2], good, bad[3]])
    assert [failures for _, failures in states] == [0, 1, 2, 0, 1, 2, 0]
    for (member, _), home in zip(states, [good, good, good, best, best, best], strict=False):
        np.testing.assert_allclose(member, home, rtol=1e-9, atol=1e-9)
    anew = states[-1][0]
    assert not any(np.allclose(anew, member, rtol=1e-3) for member in members)


def test_search_without_hops_starts_anew_after_every_descent(mission):
    m = lm_mission(mission, "indirect_1", Npop=1, candidates=1, hops=0, hop_size=0.0)
    member = adapter.generate_population(m, "LM")[0]
    ((anew, failures),) = adapter.lm_after_descents(m, [member])
    assert failures == 0
    assert not np.allclose(anew, member, rtol=1e-3)


def test_hops_stay_inside_and_are_mostly_small(mission):
    m = lm_mission(mission, hop_size=0.03)
    homes = adapter.generate_population(m, "LM")[:1].repeat(3000, axis=0)
    hopped = adapter.lm_hops(m, homes)
    assert (hopped >= m.low).all() and (hopped <= m.high).all()
    free = [i for i in range(len(m.low)) if i != m.departure_index(1)]
    moves = (abs(hopped - homes) / (m.high - m.low))[:, free]
    assert np.median(moves) == pytest.approx(0.03, rel=0.1)
    assert np.quantile(moves, 0.99) > 0.3


@pytest.mark.parametrize("name", ["indirect_2", "lt_indirect"])
def test_thrust_of_random_members_has_any_direction_and_turns_slowly(mission, name):
    """With a planet on a circle: how the angle of the thrust changes, from the equations of motion."""
    m = lm_mission(mission, name, Npop=400, turn_rate=0.5)
    members = adapter.generate_population(m, "LM")
    assert (members >= m.low).all() and (members <= m.high).all()
    costates = members[:, 1:4]
    rates, motion = adapter.costate_rates_on_a_circle(m, costates)
    l1, l2, _ = costates.T
    turning = (rates[:, 0] * l2 - l1 * rates[:, 1]) / (l1**2 + l2**2) / motion
    assert (abs(turning) <= 0.5 + 1e-9).all()
    quarters = np.histogram(np.arctan2(-l1, -l2), np.linspace(-np.pi, np.pi, 5))[0]
    assert (quarters > 0.2 * len(members)).all()


@pytest.mark.parametrize("fails", [lambda i: True, lambda i: i % 3 == 0], ids=["all", "some"])
def test_failed_integrations_do_not_stop_the_search(mission, fails):
    m = lm_mission(mission, Npop=3, Ngen=6)
    with adapter.failing_integrations(fails):
        result = adapter.run_island(m, "LM")
    assert np.isfinite(result.members).all()
    assert result.costs[0] == result.all_costs.min()


@pytest.mark.parametrize("island", ["LM", "SURROGATE", "GENERATIVE"])
def test_island_respects_pruned_limits(mission, island):
    m = adapter.set_algorithms(mission("indirect_1"), islands=(island,), migrations=0)
    gene = m.tof_index(0)
    adapter.set_pruned_limits(m, gene, 700, 720)
    result = adapter.run_island(m, island)
    assert (result.members[:, gene] >= 700).all() and (result.members[:, gene] <= 720).all()


@pytest.mark.parametrize(
    "changes",
    [
        {"Npop": 0},
        {"Ngen": 0},
        {"candidates": 0},
        {"patience": 0},
        {"longest": 1.5},
        {"damping": 0},
        {"least_progress": 1},
        {"good_enough": -1},
        {"hops": -1},
        {"hops": 1.5},
        {"hop_size": -0.1},
        {"turn_rate": -1},
    ],
)
def test_options_that_cannot_work_are_rejected(mission, changes):
    with pytest.raises(ValueError, match="LM"):
        lm_mission(mission, **changes)
