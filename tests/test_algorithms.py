"""Promises every island must keep, checked on tiny runs of GA, DE, PSO and MBH."""

import adapter
import numpy as np
import pytest

ISLANDS = ("GA", "DE", "PSO", "MBH")
MIGRATIONS = 2


@pytest.fixture(scope="module")
def chain(mission):
    """Run all four islands for MIGRATIONS rounds, sharing solutions. Cached per setting.

    MBH treats every member as feasible here, so its basin search runs too.
    """
    cache = {}

    def run(parallel):
        if parallel not in cache:
            np.random.seed(11)
            m = adapter.set_algorithms(
                mission("indirect_2"),
                parallel=parallel,
                islands=ISLANDS,
                migrations=MIGRATIONS - 1,
                MBH={"feas_tol": 1.0},
            )
            selected, results = adapter.empty_selection(m), {}
            for migration in range(MIGRATIONS):
                for name in ISLANDS:
                    adapter.set_leg_substitution(m, 0.3)
                    with adapter.count_evaluations(m) as calls:
                        results[migration, name] = adapter.run_island(m, name, selected, migration)
                    results[migration, name].counted = None if parallel else len(calls)
            cache[parallel] = results
        return cache[parallel]

    return run


in_both_modes = pytest.mark.parametrize("parallel", [False, True], ids=["serial", "parallel"])
each_island = pytest.mark.parametrize("name", ISLANDS)


def assert_valid(m, result):
    """Bounds, dates and cost of every member an island returns."""
    span = m.high - m.low
    for cost, member in zip(result.costs, result.members, strict=True):
        assert (member >= m.low - 1e-9 * span - 1e-9).all() and (member <= m.high + 1e-9 * span + 1e-9).all()
        for leg in range(1, m.legs):
            arrival = member[m.departure_index(leg - 1)] + member[m.tof_index(leg - 1)]
            assert member[m.departure_index(leg)] == pytest.approx(arrival, abs=1e-6)
        assert adapter.evaluate(m, member).cost == pytest.approx(cost, rel=1e-9)


@in_both_modes
@each_island
def test_returned_members_are_valid_and_have_the_reported_cost(chain, name, parallel):
    for migration in range(MIGRATIONS):
        result = chain(parallel)[migration, name]
        assert_valid(result.mission, result)


@in_both_modes
@each_island
def test_costs_are_sorted_and_the_best_seen_is_returned(chain, name, parallel):
    for migration in range(MIGRATIONS):
        result = chain(parallel)[migration, name]
        assert (np.diff(result.costs) >= 0).all()
        assert result.costs[0] == pytest.approx(result.all_costs.min(), rel=1e-12)
        assert result.costs[0] <= result.min_cost.min() * (1 + 1e-12)


@in_both_modes
@pytest.mark.parametrize("name", ["GA", "DE"])
def test_best_cost_never_gets_worse_between_generations(chain, name, parallel):
    """GA keeps its elite, and DE continues from its best members."""
    for migration in range(MIGRATIONS):
        best = chain(parallel)[migration, name].min_cost
        assert (np.diff(best) <= 1e-9 * best[:-1]).all()


@in_both_modes
@each_island
def test_best_cost_never_gets_worse_between_migrations(chain, name, parallel):
    """All islands are connected, so each starts from the best that any had found."""
    results = chain(parallel)
    best_before = min(results[0, other].costs[0] for other in ISLANDS)
    assert results[1, name].costs[0] <= best_before * (1 + 1e-9)


@each_island
def test_reported_evaluations_are_the_real_number(chain, name):
    for migration in range(MIGRATIONS):
        result = chain(False)[migration, name]
        assert result.evaluations == result.counted


@in_both_modes
def test_evaluation_counts_follow_the_settings(chain, parallel):
    results = chain(parallel)
    assert results[0, "GA"].evaluations == 6 * 3
    assert results[0, "DE"].evaluations == 6 * (3 + 1)
    assert results[0, "PSO"].evaluations == 6 * 3
    # 5 members, at least 2 tries in each basin, then 2 clusters of 2 with at least 2 tries each.
    assert results[0, "MBH"].evaluations >= 5 + 5 * 2 + 4 + 4 * 2


@in_both_modes
@pytest.mark.parametrize("name", ["GA", "PSO", "MBH"])
def test_leg_costs_sum_to_the_member_cost(chain, name, parallel):
    """The per-leg costs an island reports belong to the costs it reports.

    Not for DE, which reports costs of survivors but leg costs of trial members.
    See test_remembered_legs_have_their_reported_cost.
    """
    result = chain(parallel)[0, name]
    assert result.all_leg_costs.shape[1] == 2
    np.testing.assert_allclose(result.all_leg_costs.sum(axis=1), result.all_costs, rtol=1e-9)


@in_both_modes
@each_island
def test_best_solutions_are_offered_to_the_other_islands(chain, name, parallel):
    result = chain(parallel)[0, name]
    costs, members = adapter.shared_solutions(result.selected, 0, ISLANDS.index(name))
    np.testing.assert_array_equal(costs, result.costs[:3])
    np.testing.assert_array_equal(members, result.members[:3])


# ---- Other missions ------------------------------------------------------------ #


@pytest.mark.parametrize(
    "name, solver_mission",
    [(island, m) for m in ("indirect_1", "direct_1", "direct_2") for island in ISLANDS],
)
def test_islands_on_other_missions(mission, name, solver_mission):
    m = adapter.set_algorithms(mission(solver_mission), migrations=0, MBH={"feas_tol": 1.0, "N1_Outer": 4})
    adapter.set_leg_substitution(m, 0.0)
    result = adapter.run_island(m, name)
    assert_valid(m, result)
    assert result.costs[0] == pytest.approx(result.all_costs.min(), rel=1e-12)


@pytest.mark.slow
@pytest.mark.parametrize("name", ["GA", "DE", "PSO", "MBH"])
def test_islands_with_five_transfers(mission, name):
    m = adapter.set_algorithms(mission("indirect_5"), migrations=0, MBH={"feas_tol": 1.0, "N1_Outer": 4})
    adapter.set_leg_substitution(m, 0.0)
    assert_valid(m, adapter.run_island(m, name))


def test_pso_reports_the_right_member_for_one_direct_transfer(mission):
    m = adapter.set_algorithms(mission("direct_1"), migrations=0, PSO={"tspan": 1})
    assert_valid(m, adapter.run_island(m, "PSO"))


# ---- Starting populations -------------------------------------------------------- #


def dates_are_consistent(m, members):
    return all(
        abs(x[m.departure_index(leg)] - x[m.departure_index(leg - 1)] - x[m.tof_index(leg - 1)]) < 1e-6
        for x in members
        for leg in range(1, m.legs)
    )


@pytest.mark.parametrize(
    "name, solver_mission",
    [(a, s) for s in ("indirect_1", "indirect_2", "indirect_5", "direct_1", "direct_2", "direct_5") for a in ISLANDS],
)
def test_starting_population(mission, name, solver_mission):
    m = adapter.set_algorithms(
        mission(solver_mission), GA={"Npop": 40}, DE={"Npop": 40}, PSO={"Npop": 40}, MBH={"N1_Outer": 40}
    )
    population = adapter.generate_population(m, name)
    assert population.shape == (40, len(m.low))
    assert (population >= m.low - 1e-6).all() and (population <= m.high + 1e-6).all()
    assert dates_are_consistent(m, population)
    spread = (population.max(axis=0) - population.min(axis=0)) / np.where(m.high > m.low, m.high - m.low, 1)
    assert spread[m.high > m.low].min() > 0.4  # the whole range is used


@pytest.mark.parametrize("segments", [4, 20])
@pytest.mark.parametrize("name", ISLANDS)
def test_direct_solver_with_other_segment_counts(mission, name, segments):
    spec = {**mission("direct_5").spec}
    spec["thrust"] = {**spec["thrust"], "Nseg": segments}
    m = adapter.set_algorithms(adapter.build_mission(spec), migrations=0, MBH={"feas_tol": 1.0})
    assert dates_are_consistent(m, adapter.generate_population(m, name))
    adapter.set_leg_substitution(m, 0.0)
    assert_valid(m, adapter.run_island(m, name))


# ---- Operators ----------------------------------------------------------------------- #


@pytest.mark.parametrize("solver_mission", ["indirect_1", "indirect_2", "indirect_5", "direct_2"])
def test_ga_children_are_valid_and_mix_their_parents(mission, solver_mission):
    m = adapter.set_algorithms(mission(solver_mission), leg_tracking=False, GA={"Npop": 2, "pm": 0.0})
    for _ in range(20):
        p1, p2 = adapter.generate_population(m, "GA")
        children = adapter.ga_children(m, p1, p2)
        for child in children:
            assert (child >= m.low).all() and (child <= m.high + 1e-6).all()
        assert dates_are_consistent(m, children)
        # Genes are stored with 3 decimals. Without a cut inside a gene it comes from one of the parents.
        same = np.minimum(abs(children[0] - p1), abs(children[0] - p2)) < 2e-3
        assert same.mean() > 0.2


@pytest.mark.parametrize("solver_mission", ["indirect_1", "indirect_2", "indirect_5", "direct_2"])
def test_mbh_perturbation_is_small_and_valid(mission, solver_mission):
    m = adapter.set_algorithms(mission(solver_mission), MBH={"N1_Outer": 1})
    percent = 0.05
    for _ in range(20):
        x = adapter.generate_population(m, "MBH")[0]
        y = adapter.mbh_perturb(m, x, percent)
        assert (y >= m.low - 1e-6).all() and (y <= m.high + 1e-6).all()
        assert dates_are_consistent(m, [y])
        assert abs(y[0] - x[0]) <= percent * (m.high[0] - m.low[0]) + 1e-6  # share of the launch window
        genes = [i for i in range(len(x)) if i not in {m.departure_index(leg) for leg in range(m.legs)}]
        assert (abs(y - x)[genes] <= percent * abs(x[genes]) + 1e-9).all()
        assert not np.array_equal(x, y)


@pytest.mark.parametrize("loop", [1, 2])
def test_mbh_basin_returns_its_best_member(mission, loop):
    m = adapter.set_algorithms(mission("indirect_2"), MBH={"feas_tol": 1.0, "N1_Inner": 12, "N2_Inner": 12})
    start = adapter.generate_population(m, "MBH")[0]
    before = adapter.evaluate(m, start).cost
    with adapter.count_evaluations(m) as calls:
        cost, best, legs, evaluations = adapter.mbh_basin(m, start, loop)
    assert evaluations == len(calls) - 1  # one call was the starting point
    assert cost < before  # with this seed the search finds something better
    again = adapter.evaluate(m, best)
    assert again.cost == pytest.approx(cost, rel=1e-9)
    np.testing.assert_allclose(again.leg_costs, legs, rtol=1e-9)


def test_mbh_skips_the_basins_when_nothing_is_feasible(mission):
    m = adapter.set_algorithms(mission("indirect_2"), migrations=0, MBH={"feas_tol": 0.0})
    adapter.set_leg_substitution(m, 0.0)
    result = adapter.run_island(m, "MBH")
    assert result.evaluations == 5
    assert_valid(m, result)


def remember_one_member_per_leg(m):
    """Fill the memory with one member for each leg, all different. Returns what a member of only
    remembered legs looks like."""
    remembered = adapter.generate_population(adapter.set_algorithms(m, GA={"Npop": m.legs}), "GA")
    combined = remembered[0].copy()
    for leg in range(m.legs):
        genes = slice(m.departure_index(leg), m.departure_index(leg + 1))
        combined[genes] = remembered[leg][genes]
    adapter.set_best_leg_memory(m, remembered)
    return adapter.fix_dates(m, combined)


@pytest.mark.parametrize("solver_mission", ["indirect_1", "indirect_2", "indirect_5", "direct_5"])
@each_island
def test_remembered_legs_replace_the_same_leg(mission, name, solver_mission):
    """Also when the dates of the new member are out of order, as crossover and mutation make them."""
    m = adapter.set_algorithms(
        mission(solver_mission),
        leg_tracking=True,
        GA={"Npop": 20},
        DE={"Npop": 20},
        PSO={"Npop": 20},
        MBH={"N1_Outer": 20, "feas_tol": 0.0},
    )
    expected = remember_one_member_per_leg(m)
    adapter.set_leg_substitution(m, 1.0)
    members = adapter.generate_population(m, "GA")
    if name == "GA":
        new = [
            child for a, b in zip(members[::2], members[1::2], strict=True) for child in adapter.ga_children(m, a, b)
        ]
    elif name == "DE":
        new = adapter.de_trials(m, members)
    elif name == "PSO":
        new = adapter.pso_moved(m)
    else:
        new = adapter.mbh_starting_members(m)
    controls = [i for flyby in range(m.legs - 1) for i in m.control_indices(flyby)]
    for member in new:
        np.testing.assert_allclose(np.delete(member, controls), np.delete(expected, controls), rtol=0, atol=1e-6)


def test_mbh_leg_swaps_keep_dates_consistent(mission):
    m = adapter.set_algorithms(mission("indirect_2"), migrations=0, MBH={"feas_tol": 0.0})
    adapter.set_leg_substitution(m, 0.0)
    adapter.run_island(m, "GA")  # fills the best-leg memory
    adapter.set_leg_substitution(m, 0.5)
    result = adapter.run_island(m, "MBH")
    assert dates_are_consistent(m, result.members)


@each_island
def test_islands_run_before_any_leg_is_remembered(mission, name):
    m = adapter.set_algorithms(mission("indirect_2"), migrations=0, MBH={"feas_tol": 0.0})
    adapter.set_leg_substitution(m, 1.0)
    assert_valid(m, adapter.run_island(m, name))


# ---- Best-leg memory ------------------------------------------------------------------ #


@pytest.mark.parametrize(
    "name",
    [
        "GA",
        "PSO",
        "MBH",
        pytest.param(
            "DE",
            marks=pytest.mark.xfail(
                strict=True,
                reason="MGALT_DE.py:199-201 pairs the survivors with the leg costs "
                "of the trial members, which are in another order",
            ),
        ),
    ],
)
def test_remembered_legs_have_their_reported_cost(mission, name):
    m = adapter.set_algorithms(mission("indirect_2"), migrations=0, MBH={"feas_tol": 1.0})
    adapter.set_leg_substitution(m, 0.0)
    adapter.run_island(m, name)
    remembered = {}
    for members, costs in adapter.best_leg_memory(m):
        assert len(members) > 0
        remembered.update({tuple(x): legs for x, legs in zip(members, costs, strict=True)})
    for x, legs in remembered.items():
        np.testing.assert_allclose(adapter.evaluate(m, x).leg_costs, legs, rtol=1e-9)


def test_best_leg_memory_keeps_the_cheapest_of_each_leg(mission):
    m = adapter.set_algorithms(mission("indirect_2"))
    costs = np.random.rand(250, 2)
    members = np.arange(250.0)[:, None] * np.ones(len(m.low))
    adapter.remember_best_legs(m, members[:130], costs[:130])
    adapter.remember_best_legs(m, members[130:], costs[130:])
    for leg, (kept, kept_costs) in enumerate(adapter.best_leg_memory(m)):
        np.testing.assert_allclose(np.sort(kept_costs[:, leg]), np.sort(costs[:, leg])[:100])
        np.testing.assert_array_equal(costs[kept[:, 0].astype(int)], kept_costs)


# ---- Reproducibility ---------------------------------------------------------------------- #


@in_both_modes
@each_island
def test_same_seed_gives_the_same_run(mission, name, parallel):
    """The adapter derives the generator from numpy's global seed."""
    runs = []
    for _ in range(2):
        np.random.seed(5)
        m = adapter.set_algorithms(mission("indirect_2"), parallel=parallel, migrations=0, MBH={"feas_tol": 0.0})
        runs.append(adapter.run_island(m, name))
    np.testing.assert_array_equal(runs[0].costs, runs[1].costs)
    np.testing.assert_array_equal(runs[0].members, runs[1].members)


@pytest.mark.parametrize("migration", range(MIGRATIONS))
@each_island
def test_serial_and_parallel_runs_give_the_same_result(chain, name, migration):
    serial, parallel = (chain(mode)[migration, name] for mode in (False, True))
    np.testing.assert_array_equal(serial.costs, parallel.costs)
    np.testing.assert_array_equal(serial.members, parallel.members)
    np.testing.assert_array_equal(serial.all_leg_costs, parallel.all_leg_costs)
    assert serial.evaluations == parallel.evaluations


@in_both_modes
@each_island
def test_returned_and_remembered_controls_are_the_limited_ones(chain, name, parallel):
    """A solver shrinks flyby controls to the unit circle. The member that is kept must hold the ones it used."""
    result = chain(parallel)[0, name]
    controls = result.mission.control_indices(0)
    assert (np.linalg.norm(result.members[:, controls], axis=1) <= 1).all()
    for members, _ in adapter.best_leg_memory(result.mission):
        assert (np.linalg.norm(members[:, controls], axis=1) <= 1).all()
