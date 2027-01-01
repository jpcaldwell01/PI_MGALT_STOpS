"""Promises every island must keep, checked on tiny runs of GA, DE, PSO, MBH, LM and SURROGATE."""

import adapter
import numpy as np
import pytest

ISLANDS = ("GA", "DE", "PSO", "MBH", "LM", "SURROGATE")
LT = ("lt_indirect", "lt_direct", "lt_direct_onoff")  # forward shooting, without flybys
SIDES = ("indirect_5_sides", "direct_2_sides")  # with flybys on either side of the planet
MIGRATIONS = 2


@pytest.fixture(scope="module")
def chain(mission):
    """Run all islands for MIGRATIONS rounds, sharing solutions. Cached per setting.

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
        assert set(member[adapter.switches(m)]) <= {0, 1}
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
    assert results[0, "SURROGATE"].evaluations == 6 * (3 + 1)


@in_both_modes
@each_island
def test_leg_costs_sum_to_the_member_cost(chain, name, parallel):
    """The per-leg costs an island reports belong to the costs it reports."""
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
    [(island, m) for m in ("indirect_1", "direct_1", "direct_2", "direct_2_onoff", *SIDES, *LT) for island in ISLANDS],
)
def test_islands_on_other_missions(mission, name, solver_mission):
    m = adapter.set_algorithms(
        mission(solver_mission), islands=ISLANDS, migrations=0, MBH={"feas_tol": 1.0, "N1_Outer": 4}
    )
    adapter.set_leg_substitution(m, 0.0)
    result = adapter.run_island(m, name)
    assert_valid(m, result)
    assert result.costs[0] == pytest.approx(result.all_costs.min(), rel=1e-12)


@pytest.mark.slow
@each_island
def test_islands_with_five_transfers(mission, name):
    m = adapter.set_algorithms(
        mission("indirect_5"), islands=ISLANDS, migrations=0, MBH={"feas_tol": 1.0, "N1_Outer": 4}
    )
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
    [
        (a, s)
        for s in (
            "indirect_1",
            "indirect_2",
            "indirect_5",
            "direct_1",
            "direct_2",
            "direct_5",
            "direct_2_onoff",
            *SIDES,
            *LT,
        )
        for a in ISLANDS
    ],
)
def test_starting_population(mission, name, solver_mission):
    m = adapter.set_algorithms(
        mission(solver_mission),
        GA={"Npop": 40},
        DE={"Npop": 40},
        PSO={"Npop": 40},
        MBH={"N1_Outer": 40},
        LM={"Npop": 40, "candidates": 1, "turn_rate": None},  # aimed costates do not fill their range, see test_lm.py
        SURROGATE={"Npop": 40},
    )
    population = adapter.generate_population(m, name)
    assert population.shape == (40, len(m.low))
    assert (population >= m.low - 1e-6).all() and (population <= m.high + 1e-6).all()
    assert dates_are_consistent(m, population)
    assert np.isin(population[:, adapter.switches(m)], [0, 1]).all()
    spread = (population.max(axis=0) - population.min(axis=0)) / np.where(m.high > m.low, m.high - m.low, 1)
    assert spread[m.high > m.low].min() > 0.4  # the whole range is used


@pytest.mark.parametrize("segments", [4, 20])
@pytest.mark.parametrize("name", ISLANDS)
def test_direct_solver_with_other_segment_counts(mission, name, segments):
    spec = {**mission("direct_5").spec}
    spec["thrust"] = {**spec["thrust"], "Nseg": segments}
    m = adapter.set_algorithms(adapter.build_mission(spec), islands=ISLANDS, migrations=0, MBH={"feas_tol": 1.0})
    assert dates_are_consistent(m, adapter.generate_population(m, name))
    adapter.set_leg_substitution(m, 0.0)
    assert_valid(m, adapter.run_island(m, name))


# ---- Operators ----------------------------------------------------------------------- #


@pytest.mark.parametrize("solver_mission", ["indirect_1", "indirect_2", "indirect_5", "direct_2", *SIDES])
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
    remembered = adapter.generate_population(adapter.set_algorithms(m, GA={"Npop": 6}), "GA")[: m.legs]
    combined = remembered[0].copy()
    for leg in range(m.legs):
        genes = slice(m.departure_index(leg), m.departure_index(leg + 1))
        combined[genes] = remembered[leg][genes]
    adapter.set_best_leg_memory(m, remembered)
    return adapter.fix_dates(m, combined)


@pytest.mark.parametrize("solver_mission", ["indirect_1", "indirect_2", "indirect_5", "direct_5", *SIDES])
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
    elif name == "SURROGATE":
        new = adapter.surrogate_candidates(m, members)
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
    m = adapter.set_algorithms(mission("indirect_2"), islands=ISLANDS, migrations=0, MBH={"feas_tol": 0.0})
    adapter.set_leg_substitution(m, 1.0)
    assert_valid(m, adapter.run_island(m, name))


# ---- Best-leg memory ------------------------------------------------------------------ #


@each_island
def test_remembered_legs_have_their_reported_cost(mission, name):
    m = adapter.set_algorithms(mission("indirect_2"), islands=ISLANDS, migrations=0, MBH={"feas_tol": 1.0})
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
        m = adapter.set_algorithms(
            mission("indirect_2"), parallel=parallel, islands=ISLANDS, migrations=0, MBH={"feas_tol": 0.0}
        )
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


# ---- Fair choices ------------------------------------------------------------------ #
# Each of these counts many random choices. With the fixed seed they always give the same result.


def test_every_ga_parent_is_equally_likely(mission):
    """Also the best member, which is always among the parents."""
    m = adapter.set_algorithms(
        mission("indirect_1"), leg_tracking=False, GA={"Npop": 8, "T": 2, "elite": 1, "pm": 0.0, "pc": 0.0}
    )
    ranked = np.tile((m.low + m.high) / 2, (8, 1))
    ranked[:, m.tof_index(0)] = m.low[m.tof_index(0)] + np.arange(8)
    # Without crossover and mutation, children are copies of their parents.
    times = np.concatenate(
        [adapter.ga_next_generation(m, ranked, np.arange(8))[1:, m.tof_index(0)] for _ in range(500)]
    )
    share_of_best = np.mean(times < m.low[m.tof_index(0)] + 0.5)
    assert share_of_best == pytest.approx(1 / 4, abs=0.04)  # the elite and the winners of three tournaments


@pytest.mark.parametrize("elite", [0, 1, 2, 3])
def test_ga_elite_is_kept_and_only_the_others_fight(mission, elite):
    m = adapter.set_algorithms(mission("indirect_1"), GA={"T": 2, "elite": elite})
    ranked = np.arange(11)[:, None]
    fighters = np.zeros(11)
    for _ in range(300):
        parents = adapter.ga_tournament(m, ranked)[:, 0]
        np.testing.assert_array_equal(parents[:elite], np.arange(elite))
        assert len(set(parents)) == len(parents) == elite + (11 - elite) // 2
        fighters[parents[elite:]] += 1
    assert (fighters[:elite] == 0).all()
    assert fighters[elite:-1].min() > 0  # everyone but the last can win
    assert (np.diff(fighters[elite:]) < 60).all()  # and better members win more often


@pytest.mark.parametrize("probability", [0.0, 1.0])
def test_crossover_keeps_or_swaps_whole_parents(mission, probability):
    """If no piece or every piece is swapped, the children are the parents. Checks the conversion to bits and back."""
    m = adapter.set_algorithms(mission("indirect_2"), GA={"pc": probability})
    parents = [[2459500.125, -0.5, 0.999, 0, 1448.001], [2459154.5, 1, -0.001, 0, 7]]
    children = adapter.ga_crossover(m, *parents)
    np.testing.assert_allclose(children, parents[:: -1 if probability else 1], rtol=0, atol=1e-9)


@pytest.mark.parametrize("method", ["random_crossover", "uniform_crossover"])
def test_crossover_treats_every_bit_the_same(mission, method):
    """Each child takes each bit from the other parent with the crossover probability, also the first and last."""
    m = adapter.set_algorithms(mission("indirect_1"), GA={"mate_method": method, "cross_points": 5, "pc": 0.7})
    ones = 1.0232  # stored as 1023: ten bits that are all 1
    taken, runs = np.zeros((2, 40)), 3000
    for _ in range(runs):
        first, second = adapter.ga_crossover(m, [0.0] * 4, [ones] * 4)
        for child, changed, unchanged in ((0, first, "0"), (1, second, "1")):
            bits = "".join(f"{round(gene * 1000):010b}" for gene in changed)
            taken[child] += [bit != unchanged for bit in bits]
    np.testing.assert_allclose(taken / runs, 0.7, atol=0.045)  # 5 standard deviations


def test_random_crossover_cuts_anywhere(mission):
    m = adapter.set_algorithms(mission("indirect_1"), GA={"cross_points": 1, "pc": 0.5})
    cuts = np.zeros(39)
    for _ in range(4000):
        child, _ = adapter.ga_crossover(m, [0.0] * 4, [1.0232] * 4)
        bits = np.array([int(bit) for gene in child for bit in f"{round(gene * 1000):010b}"])
        cuts[np.flatnonzero(np.diff(bits))] += 1
    expected = cuts.sum() / 39  # about 51 for each place
    assert abs(cuts - expected).max() < 5 * np.sqrt(expected)


def test_pso_informants_share_the_best_they_have_found(mission):
    """Also when they have moved on to a worse place, and before they move themselves."""
    m = adapter.set_algorithms(mission("indirect_1"), PSO={"Npop": 5, "K": 4})  # everyone informs everyone
    costs = [[5, 3, 4, 9, 7], [6, 8, 9, 2, 9], [7, 9, 9, 9, 9]]
    for steps, expected in ((1, [3, 4, 3, 3, 3]), (2, [2, 2, 2, 3, 2]), (3, [2, 2, 2, 3, 2])):
        positions, known, known_costs = adapter.pso_shared(m, costs[:steps])
        np.testing.assert_array_equal(known_costs, expected)
        for position, cost in zip(known, known_costs, strict=True):
            step, bee = np.argwhere(np.array(costs[:steps]) == cost)[0]
            np.testing.assert_array_equal(position, positions[step, bee])


def test_pso_informants_tell_later_what_they_found_first(mission):
    """With one informant at a time, a bee often meets another one only after that has left its best place."""
    m = adapter.set_algorithms(mission("indirect_1"), PSO={"Npop": 6, "K": 1})
    costs = [[1, 11, 12, 13, 14, 15]] + [[20 + i] * 6 for i in range(40)]
    _, _, known_costs = adapter.pso_shared(m, costs)
    np.testing.assert_array_equal(known_costs[1:], 1)


@pytest.mark.parametrize("bees, wanted", [(8, 3), (8, 1), (4, 3), (3, 5)])
def test_pso_informants_are_different_and_equally_likely(mission, bees, wanted):
    m = adapter.set_algorithms(mission("indirect_1"), PSO={"Npop": bees, "K": wanted})
    expected = min(wanted, bees - 1)
    for bee in (0, 1, bees - 1):
        chosen = np.zeros(bees)
        for _ in range(1500):
            informants = adapter.pso_informants(m, bee)
            assert len(informants) == len(set(informants)) == expected
            chosen[informants] += 1
        assert chosen[bee] == 0
        np.testing.assert_allclose(np.delete(chosen, bee) / 1500, expected / (bees - 1), atol=0.065)


def test_bees_remember_the_exact_cost_of_their_best_position(mission):
    """Without rounding: from 1.9 to 1.2 is an improvement, and from 0.9 to 0.5."""
    m = adapter.set_algorithms(mission("indirect_1"), PSO={"Npop": 4})
    costs = [[1.9, 0.9, 5.5, 7.0], [1.2, 0.5, 5.6, 6.9], [1.5, 0.7, 5.4, 9.0]]
    np.testing.assert_array_equal(adapter.pso_own_best_costs(m, costs), [1.2, 0.5, 5.4, 6.9])


def test_crossover_does_not_shift_the_variables(mission):
    """Variables are rounded to 3 decimals. Cutting them off instead lowers some a little in every generation."""
    m = adapter.set_algorithms(mission("indirect_1"))
    start = np.random.uniform(-1, 1, 500)
    genes = start.copy()
    for _ in range(50):
        genes, _ = adapter.ga_crossover(m, genes, genes)
    assert abs(genes - start).max() < 0.0021
    assert abs(np.mean(genes - start)) < 1e-4


@pytest.mark.parametrize("count", [4, 7])
def test_de_base_vectors_never_start_from_the_member_itself(count):
    """And come from every other member about as often. Each member is used once."""
    used = np.zeros((count, count))
    for _ in range(3000):
        bases = adapter.de_base_vectors(count)
        np.testing.assert_array_equal(np.sort(bases), np.arange(count))
        used[np.arange(count), bases] += 1
    assert (np.diag(used) == 0).all()
    others = used[~np.eye(count, dtype=bool)] / 3000 * (count - 1)
    np.testing.assert_allclose(others, 1, atol=0.25)


# ---- On/off thrust ---------------------------------------------------------------------- #


def test_on_off_thrust_has_a_switch_for_each_segment(mission):
    m = mission("direct_2_onoff")
    segments = m.spec["thrust"]["Nseg"]
    first = [m.departure_index(leg) + 1 for leg in range(m.legs)]
    expected = [start + 2 * segment for start in first for segment in range(segments)]
    np.testing.assert_array_equal(adapter.switches(m), expected)
    assert (m.high[expected] == 1).all()
    np.testing.assert_array_equal(m.low[expected], [1] + [0] * (len(expected) - 1))  # on at the departure
    assert len(adapter.switches(mission("direct_2"))) == len(adapter.switches(mission("indirect_2"))) == 0


def test_mbh_flips_switches_both_ways(mission):
    """With the probability that is the size of the other changes."""
    m = mission("direct_2_onoff")
    free = adapter.switches(m)[1:]  # the first one is always on
    x = (m.low + m.high) / 2
    x[adapter.switches(m)] = 1
    x[free[::2]] = 0
    changed = np.zeros(len(free))
    for _ in range(400):
        y = adapter.mbh_perturb(m, x, 0.1)
        assert y[adapter.switches(m)[0]] == 1
        assert np.isin(y[free], [0, 1]).all()
        changed += y[free] != x[free]
    assert changed[::2].mean() / 400 == pytest.approx(0.1, abs=0.015)
    assert changed[1::2].mean() / 400 == pytest.approx(0.1, abs=0.015)


@pytest.mark.parametrize("name", ["GA", "DE", "PSO"])
def test_new_members_have_whole_switches(mission, name):
    m = adapter.set_algorithms(mission("direct_2_onoff"), leg_tracking=False, PSO={"Npop": 20}, GA={"Npop": 20})
    members = adapter.generate_population(m, "GA")
    if name == "GA":
        new = [
            child for a, b in zip(members[::2], members[1::2], strict=True) for child in adapter.ga_children(m, a, b)
        ]
    elif name == "DE":
        new = adapter.de_trials(m, members)
    else:
        new = adapter.pso_moved(m)
    values = np.array(new)[:, adapter.switches(m)]
    assert np.isin(values, [0, 1]).all()
    assert (values[:, 0] == 1).all()
    assert 0.2 < values[:, 1:].mean() < 0.8


@each_island
@pytest.mark.parametrize("solver_mission", SIDES)
def test_islands_try_both_sides_of_the_planets(mission, name, solver_mission):
    m = adapter.set_algorithms(
        mission(solver_mission),
        leg_tracking=False,
        PSO={"Npop": 40},
        MBH={"N1_Outer": 1},
        SURROGATE={"Npop": 40},
    )
    sides = [m.side_index(flyby) for flyby in range(m.legs - 1)]
    np.testing.assert_array_equal(adapter.switches(m), sides)
    members = np.array([adapter.generate_population(m, "MBH")[0] for _ in range(40)])
    if name == "GA":
        new = [
            child for a, b in zip(members[::2], members[1::2], strict=True) for child in adapter.ga_children(m, a, b)
        ]
    elif name == "DE":
        new = adapter.de_trials(m, members)
    elif name == "PSO":
        new = adapter.pso_moved(m)
    elif name == "SURROGATE":
        new = adapter.surrogate_candidates(m, members)
    else:
        new = [adapter.mbh_perturb(m, x, 0.5) for x in members]
    values = np.array(new)[:, sides]
    assert np.isin(values, [0, 1]).all()
    assert (0.1 < values.mean(axis=0)).all() and (values.mean(axis=0) < 0.9).all()
