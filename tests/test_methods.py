"""The methods of GA, DE and the sharing between islands that can be chosen in the options.

Only their MATLAB text exists, in comments of commit 8a5b7cb. As they are random, these tests look at
what must always hold and at how often things happen. With the fixed seed they give the same result each time.
"""

import adapter
import numpy as np
import pytest

GA_METHODS = ("tournament", "total_random_replacement", "natural_selection", "thresholding", "weighted_random")
SURVIVAL = ("tournament", "natural_selection", "weighted_random")


# ---- Roulette wheel ------------------------------------------------------------------- #


def first_picks(costs, weight, count=1, runs=20000):
    picks = np.array([adapter.roulette(costs, count, weight) for _ in range(runs)])
    return np.array([np.mean(picks == i, axis=0) for i in range(len(costs))])


def test_roulette_by_rank():
    """4/10 for the best of four members to 1/10 for the worst, whatever their order and costs."""
    np.testing.assert_allclose(first_picks([7, 1, 1000, 3], "rank")[:, 0], [0.2, 0.4, 0.1, 0.3], atol=0.017)


def test_roulette_by_cost():
    """In proportion to the distance from the highest cost. The DE of MATLAB did the opposite."""
    np.testing.assert_allclose(first_picks([10, 4, 0, 8], "cost")[:, 0], [0, 6 / 18, 10 / 18, 2 / 18], atol=0.017)


def test_roulette_goes_on_with_those_that_are_left():
    """MATLAB (GA) forgot which chance belonged to which member after the first pick."""
    chance = np.array([0.4, 0.3, 0.2, 0.1])
    second = [sum(chance[j] * chance[i] / (1 - chance[j]) for j in range(4) if j != i) for i in range(4)]
    np.testing.assert_allclose(first_picks([1, 2, 3, 4], "rank", 2)[:, 1], second, atol=0.017)


@pytest.mark.parametrize("weight", ["rank", "cost"])
@pytest.mark.parametrize("costs", [[3, 1, 2, 9, 4], [5, 5, 5, 5, 5], [1, 1, 1, 1, 1e16]])
def test_roulette_never_picks_a_member_twice(costs, weight):
    for count in (0, 1, 3, 5):
        picks = adapter.roulette(costs, count, weight)
        assert len(set(picks)) == len(picks) == count and set(picks) <= set(range(5))


def test_roulette_of_equal_costs_is_fair():
    np.testing.assert_allclose(first_picks([5, 5, 5, 5], "cost")[:, 0], 0.25, atol=0.017)


# ---- GA ---------------------------------------------------------------------------------- #


def ga_mission(mission, name="indirect_1", **options):
    return adapter.set_algorithms(mission(name), leg_tracking=False, migrations=0, GA=options)


def parents_of(mission, method, costs, **options):
    m = ga_mission(mission, Npop=len(costs), gen_method=method, **options)
    return adapter.ga_parents(m, np.arange(len(costs))[:, None], costs)[:, 0]


def test_ga_parents_of_each_method(mission):
    costs = [1, 2, 5, 5, 8, 9]
    all_of_them = np.arange(6)
    np.testing.assert_array_equal(parents_of(mission, "total_random_replacement", costs, elite=2), all_of_them)
    for elite, keep in ((0, 2), (1, 2), (2, 4)):
        parents = parents_of(mission, "natural_selection", costs, elite=elite, N_keep=keep)
        np.testing.assert_array_equal(parents, all_of_them[: elite + keep])
    for threshold, count in ((5, 4), (4.9, 2), (100, 6), (0, 1)):  # the elite is always there
        parents = parents_of(mission, "thresholding", costs, elite=1, threshold=threshold)
        np.testing.assert_array_equal(parents, all_of_them[:count])


@pytest.mark.parametrize("weight, expected", [("rank", [0.4, 0.3, 0.2, 0.1]), ("cost", [8 / 14, 5 / 14, 1 / 14, 0])])
def test_ga_weighted_random_parents(mission, weight, expected):
    m = ga_mission(mission, Npop=6, gen_method="weighted_random", elite=2, N_keep=1, weight=weight)
    costs, count = [0, 1, 2, 5, 9, 10], np.zeros(6)
    for _ in range(8000):
        parents = adapter.ga_parents(m, np.arange(6)[:, None], costs)[:, 0]
        np.testing.assert_array_equal(parents[:2], [0, 1])
        assert len(parents) == 3
        count[parents[2]] += 1
    np.testing.assert_allclose(count[2:] / 8000, expected, atol=0.028)


@pytest.mark.parametrize("method", GA_METHODS)
def test_ga_next_generation(mission, method):
    """The best members survive unchanged, except when everyone is replaced. The rest are children of the parents."""
    m = ga_mission(mission, Npop=9, gen_method=method, elite=2, N_keep=3, threshold=4, pm=0.0, pc=0.0)
    members = adapter.generate_population(m, "GA")
    costs = np.array([5, 3, 9, 1, 7, 8, 2, 6, 4])
    order = np.argsort(costs)
    # The worst member never wins a tournament, and has no chance on a roulette wheel by cost
    allowed = {"natural_selection": 5, "thresholding": 4, "total_random_replacement": 9}.get(method, 8)
    seen = set()
    for _ in range(60):
        new = adapter.ga_next_generation(m, members, costs)
        assert new.shape == members.shape
        if method != "total_random_replacement":
            np.testing.assert_array_equal(new[:2], members[order[:2]])
        # without crossover and mutation each child is a copy of a parent, rounded to 3 decimals
        gaps = abs(new[:, None] - members[order]).max(axis=2)
        assert (gaps.min(axis=1) < 1.1e-3).all()
        seen |= set(gaps.argmin(axis=1))
    assert seen == set(range(allowed))


@pytest.mark.parametrize("solver_mission", ["indirect_2", "direct_2_onoff"])
def test_ga_starts_again_if_no_cost_is_below_the_threshold(mission, solver_mission):
    m = ga_mission(mission, solver_mission, Npop=6, gen_method="thresholding", threshold=0.5, elite=1)
    members = adapter.generate_population(m, "GA")
    new = adapter.ga_next_generation(m, members, [5, 3, 9, 1, 7, 8])
    np.testing.assert_array_equal(new[0], members[3])
    assert not np.isin(new[1:, 0], members[:, 0]).any()
    assert set(np.ravel(new[:, adapter.switches(m)])) <= {0, 1}
    for leg in range(1, m.legs):  # MATLAB let the dates of the legs disagree here
        arrival = new[:, m.departure_index(leg - 1)] + new[:, m.tof_index(leg - 1)]
        np.testing.assert_allclose(new[:, m.departure_index(leg)], arrival, rtol=0, atol=1e-6)


def test_blending_stays_near_the_parents(mission):
    m = ga_mission(mission, mate_method="blending", pc=1.0, OB=0.25)
    first, second = np.array([0.0, 10.0, -4.0]), np.array([1.0, 6.0, -4.0])
    shares = []
    for _ in range(4000):
        for child in adapter.ga_blend(m, first, second, [1, 1, 1]):
            assert child[2] == pytest.approx(-4)
            shares.append((child[:2] - second[:2]) / (first - second)[:2])
    shares = np.array(shares)
    assert -0.25 <= shares.min() < -0.24 and 1.24 < shares.max() <= 1.25
    np.testing.assert_allclose(shares.mean(axis=0), 0.5, atol=0.025)
    np.testing.assert_allclose(shares.std(axis=0), 1.5 / np.sqrt(12), atol=0.025)
    assert abs(np.corrcoef(shares.T)[0, 1]) < 0.06  # another share for each variable


def test_variables_that_are_not_blended_stay_with_their_own_parent(mission):
    m = ga_mission(mission, mate_method="blending", pc=0.3)
    first, second = np.zeros(1000), np.ones(1000)
    children = adapter.ga_blend(m, first, second, first)
    for child, parent in zip(children, (first, second), strict=True):
        assert np.mean(child == parent) == pytest.approx(0.7, abs=0.075)


def test_blending_moves_the_children_of_equal_parents_a_little(mission):
    """In MATLAB one of the two moved by about the whole range of each variable, and so ended at its limit."""
    m = ga_mission(mission, mate_method="blending", pc=1.0, OB=0.1)
    parent, ranges = np.array([5.0, 100.0]), np.array([1.0, 50.0])
    moves = np.array([adapter.ga_blend(m, parent, parent, ranges) for _ in range(3000)]) - parent
    assert (abs(moves) <= 0.1 * ranges + 1e-12).all()
    np.testing.assert_allclose(moves.mean(axis=0) / ranges, 0, atol=0.006)
    np.testing.assert_allclose(abs(moves).max(axis=0) / ranges, 0.1, atol=0.001)


@pytest.mark.parametrize("solver_mission", ["indirect_2", "direct_2_onoff", "lt_direct_onoff"])
def test_blended_children_are_valid(mission, solver_mission):
    m = ga_mission(mission, solver_mission, Npop=2, mate_method="blending", OB=0.5)
    for _ in range(20):
        for child in adapter.ga_children(m, *adapter.generate_population(m, "GA")):
            assert (child >= m.low - 1e-9).all()
            assert set(child[adapter.switches(m)]) <= {0, 1}
            for leg in range(1, m.legs):
                arrival = child[m.departure_index(leg - 1)] + child[m.tof_index(leg - 1)]
                assert child[m.departure_index(leg)] == pytest.approx(arrival, abs=1e-6)


# ---- DE ------------------------------------------------------------------------------------- #


def de_trials(mission, count=6, **options):
    """Members and trials in units in which every variable goes from 0 to 1, away from the limits."""
    m = adapter.set_algorithms(mission("indirect_1"), leg_tracking=False, DE={"Npop": count, "pc": 1.0, **options})
    genes = [i for i in range(len(m.low)) if i != 0]
    low, span = m.low[genes], (m.high - m.low)[genes]
    members = np.tile((m.low + m.high) / 2, (count, 1))
    members[:, genes] = low + span * np.random.uniform(0.45, 0.55, (count, len(genes)))
    return ((members[:, genes] - low) / span), (adapter.de_trials(m, members)[:, genes] - low) / span


def explained(members, trial, bases, scales):
    """The base, pair and scale factors of a trial, if there is only one possibility."""
    found = []
    for base in bases:
        for i in range(len(members)):
            for j in range(len(members)):
                if len({base, i, j}) == 3:
                    factors = (trial - members[base]) / (members[i] - members[j])
                    if (factors > scales[0] - 1e-6).all() and (factors < scales[1] + 1e-6).all():
                        found.append((base, i, j, factors))
    return found


@pytest.mark.parametrize("scale_method, scale", [("constant", 0.7), ("dither", (0.5, 0.9)), ("jitter", (0.5, 0.9))])
@pytest.mark.parametrize("base_method", ["random", "best_so_far"])
def test_de_trials(mission, base_method, scale_method, scale):
    """Base + factor * (difference of two others), with the factor and base that the methods promise."""
    used, all_factors = [], []
    for _ in range(30):
        members, trials = de_trials(mission, sel_method=base_method, F_method=scale_method, F=scale)
        for target, trial in enumerate(trials):
            bases = [0] if base_method == "best_so_far" else range(len(members))
            found = explained(members, trial, bases, np.broadcast_to(scale, 2))
            assert len(found) == 1
            base, first, second, factors = found[0]
            assert target not in (first, second)
            assert base_method == "best_so_far" or base != target
            used.append(base)
            all_factors.append(factors)
    spread = np.ptp(all_factors, axis=1)
    if scale_method == "constant":
        np.testing.assert_allclose(all_factors, 0.7, atol=1e-6)
    elif scale_method == "dither":  # one factor for the member
        assert spread.max() < 1e-6 and 0.3 < np.ptp(all_factors) < 0.4
    else:  # one for each variable
        assert np.median(spread) > 0.2
    if base_method == "random":  # each member is the base of one trial
        np.testing.assert_array_equal(np.bincount(used), 30)


def survivors(mission, costs, **options):
    m = adapter.set_algorithms(mission("indirect_1"), DE={"Npop": len(costs) // 2, **options})
    return adapter.de_survivors(m, costs)


def test_de_natural_selection_keeps_the_best_half(mission):
    kept = survivors(mission, [5, 3, 9, 1, 7, 8, 2, 6], surv_method="natural_selection")
    np.testing.assert_array_equal(np.sort(kept), [1, 2, 3, 5])


@pytest.mark.parametrize("weight", ["cost", "rank"])
def test_de_weighted_survival_favours_low_costs(mission, weight):
    """MATLAB favoured high costs for 'cost', and the order in the population for 'rank'."""
    costs, count = [5, 3, 9, 1, 7, 8, 2, 6], np.zeros(10)
    for _ in range(3000):
        kept = survivors(mission, costs, surv_method="weighted_random", weight=weight).astype(int)
        assert len(set(kept)) == len(kept) == 4
        count[kept] += 1
    shares = count[np.sort(costs)]
    assert (np.diff(shares) < 0).all() and shares[0] > 2 * shares[-1]


# ---- Sharing between islands ------------------------------------------------------------------ #


def offered(method, share, costs, **kwargs):
    """Costs that an island offers. Each member holds its own cost."""
    options = adapter.island_settings(["GA"], 1, share, receive=1, selection_method=method, **kwargs)
    selected = adapter.empty_shared_list(options)
    members = np.array(costs, dtype=float)[:, None]
    selected = adapter.select_for_sharing(options, costs, members, selected, 0, 0)
    out, members = adapter.shared_solutions(selected, 0, 0)
    np.testing.assert_array_equal(out, members[:, 0])
    assert (np.diff(out) > 0).all()  # best first
    return out


def test_selection_by_threshold():
    costs = [5, 3, 9, 1, 7]
    np.testing.assert_array_equal(offered("threshold", 5, costs), [1, 3, 5])
    np.testing.assert_array_equal(offered("threshold", 0.5, costs), [])
    np.testing.assert_array_equal(offered("threshold", 1e3, costs), [1, 3, 5, 7, 9])


@pytest.mark.parametrize(
    "method, expected",
    [("random", [0.25] * 4), ("rank_weighted", [0.4, 0.3, 0.2, 0.1]), ("cost_weighted", [9 / 20, 7 / 20, 4 / 20, 0])],
)
def test_random_selection(method, expected):
    """MATLAB could offer the same solution twice, and favoured high costs for 'cost_weighted'."""
    costs, count = [1, 3, 6, 10], np.zeros(11)
    for _ in range(6000):
        count[offered(method, 1, costs).astype(int)] += 1
    np.testing.assert_allclose(count[costs] / 6000, expected, atol=0.033)
    assert len(offered(method, 3, costs)) == 3
    np.testing.assert_array_equal(offered(method, 9, costs), costs)  # no more than there are


def received(method, receive, costs, population=6):
    options = adapter.island_settings(["GA", "GA"], 1, 20, receive=receive, replacement_method=method)
    selected = adapter.empty_shared_list(options)
    for i, part in enumerate((costs[::2], costs[1::2])):
        members = np.array(part, dtype=float)[:, None]
        selected = adapter.select_for_sharing(options, part, members, selected, i, 0)
    out = adapter.receive_shared(options, selected, 0, 0, np.full((population, 1), -1.0))[:, 0]
    count = np.sum(out >= 0)
    assert (out[count:] == -1).all()  # the rest of the population stays
    return out[:count]


def test_replacement_methods():
    costs = [5, 3, 9, 1, 7]
    np.testing.assert_array_equal(received("all", 0, costs), [1, 3, 5, 7, 9])
    np.testing.assert_array_equal(received("all", 0, costs, population=2), [1, 3])
    np.testing.assert_array_equal(received("threshold_cost", 5, costs), [1, 3, 5])
    np.testing.assert_array_equal(received("threshold_cost", 0, costs), [])
    np.testing.assert_array_equal(received("threshold_percent", 0.5, costs), [1, 3, 5])  # 2.5 rounds up
    np.testing.assert_array_equal(received("threshold_percent", 1.0, costs), [1, 3, 5, 7, 9])


def test_random_replacement_takes_different_solutions_equally_often():
    """MATLAB removed the wrong solution from its list, so it could take one twice."""
    costs, count = [5, 3, 9, 1, 7], np.zeros(10)
    for _ in range(4000):
        taken = received("random_n", 2, costs).astype(int)
        assert len(set(taken)) == len(taken) == 2
        count[taken] += 1
    np.testing.assert_allclose(count[costs] / 4000, 0.4, atol=0.04)
    assert set(received("random_n", 20, costs)) == set(costs)


def test_each_island_can_have_its_own_methods():
    options = adapter.island_settings(
        ["GA", "DE"], 1, (2, 6.0), selection_method=("natural_selection", "threshold"), receive=(0.5, 3),
        replacement_method=("threshold_percent", "best_n"),
    )  # fmt: skip
    selected = adapter.empty_shared_list(options)
    for i, costs in enumerate(([5, 1, 3], [2, 4, 6, 8])):
        members = np.array(costs, dtype=float)[:, None]
        selected = adapter.select_for_sharing(options, costs, members, selected, i, 0)
    np.testing.assert_array_equal(selected[0][0].costs, [1, 3])
    np.testing.assert_array_equal(selected[0][1].costs, [2, 4, 6])
    start = np.full((6, 1), -1.0)
    np.testing.assert_array_equal(adapter.receive_shared(options, selected, 0, 0, start)[:4, 0], [1, 2, 3, -1])
    np.testing.assert_array_equal(adapter.receive_shared(options, selected, 0, 1, start)[:4, 0], [1, 2, 3, -1])


def test_methods_move_together_with_their_island(mission):
    """MBH moves behind the other islands if best legs are tracked."""
    m = adapter.set_algorithms(
        mission("indirect_2"),
        leg_tracking=True,
        islands=("MBH", "GA", "DE"),
        sharing={"selection_method": ("random", "threshold", "natural_selection"), "replacement_method": "all"},
    )
    adapter.check_inputs(m)
    options = m.config.islands
    assert dict(zip(options.algorithms, options.selection_method, strict=True)) == {
        "MBH": "random", "GA": "threshold", "DE": "natural_selection",
    }  # fmt: skip
    assert options.replacement_method == "all"


# ---- Complete runs and wrong options -------------------------------------------------------------- #


@pytest.mark.parametrize(
    "island, options",
    [
        *(("GA", {"gen_method": m, "N_keep": 3, "threshold": 1e6}) for m in GA_METHODS),
        ("GA", {"gen_method": "weighted_random", "weight": "rank", "N_keep": 5}),
        ("GA", {"mate_method": "blending"}),
        *(("DE", {"surv_method": m}) for m in SURVIVAL),
        ("DE", {"sel_method": "random", "F_method": "dither"}),
        ("DE", {"sel_method": "best_so_far", "F_method": "constant", "F": 0.7}),
    ],
)
@pytest.mark.parametrize("name", ["indirect_2", "direct_2_onoff"])
def test_islands_run_with_every_method(mission, name, island, options):
    m = adapter.set_algorithms(mission(name), migrations=0, **{island: options})
    adapter.check_inputs(m)
    result = adapter.run_island(m, island)
    assert (np.diff(result.costs) >= 0).all()
    assert result.costs[0] == pytest.approx(np.min(result.all_costs))
    for cost, member in zip(result.costs, result.members, strict=True):
        assert adapter.evaluate(m, member).cost == pytest.approx(cost, rel=1e-9)
        assert (member >= m.low - 1e-6).all() and (member <= m.high + 1e-6).all()


@pytest.mark.parametrize(
    "selection, replacement",
    [("random", "all"), ("threshold", "random_n"), ("rank_weighted", "threshold_cost"), ("cost_weighted", "best_n")],
)
def test_optimization_with_other_ways_of_sharing(mission, selection, replacement):
    m = adapter.set_algorithms(
        mission("indirect_1"),
        share=1e12 if selection == "threshold" else 3,
        sharing={
            "receive": 1e12 if replacement == "threshold_cost" else 3,
            "selection_method": selection,
            "replacement_method": replacement,
        },
    )
    adapter.check_inputs(m)
    selected = adapter.empty_selection(m)
    first = [adapter.run_island(m, name, selected, 0) for name in m.config.islands.algorithms]
    second = [adapter.run_island(m, name, selected, 1) for name in m.config.islands.algorithms]
    for result in first + second:
        assert adapter.evaluate(m, result.members[0]).cost == pytest.approx(result.costs[0], rel=1e-9)


@pytest.mark.parametrize(
    "name, value, message",
    [
        ("GA.gen_method", "magic", "magic"),
        ("GA.weight", "colour", "colour"),
        ("GA.OB", -0.1, "negative"),
        ("DE.sel_method", "magic", "magic"),
        ("DE.surv_method", "magic", "magic"),
        ("DE.weight", "colour", "colour"),
        ("DE.F_method", "constant", "one number"),
        ("DE.F", 0.7, "a range"),
    ],
)
def test_wrong_options_are_refused(mission, name, value, message):
    m = adapter.set_algorithms(mission("indirect_2"))
    adapter.change_input(m, name, value)
    with pytest.raises(ValueError, match=message):
        adapter.check_inputs(m)


@pytest.mark.parametrize("keep", [0, 6])
def test_ga_cannot_keep_more_than_there_are(mission, keep):
    with pytest.raises(ValueError, match="keep"):
        ga_mission(mission, Npop=6, elite=1, gen_method="weighted_random", N_keep=keep)


@pytest.mark.parametrize(
    "changes, message",
    [
        ({"selection_method": "magic"}, "magic"),
        ({"replacement_method": ("all", "magic")}, "magic"),
        ({"selection_method": ("random",)}, "one for each"),
        ({"share": 0.5}, "share must be a number of solutions"),
        ({"receive": 2.5}, "receive must be a number of solutions"),
        ({"receive": 15, "replacement_method": "threshold_percent"}, "between 0 and 1"),
    ],
)
def test_wrong_ways_of_sharing_are_refused(changes, message):
    with pytest.raises(ValueError, match=message):
        adapter.island_settings(["GA", "DE"], 1, **{"share": 3, **changes})


# ---- PSO ------------------------------------------------------------------------------------ #


def test_bees_lose_confidence_in_their_own_velocity(mission):
    m = adapter.set_algorithms(mission("indirect_1"), PSO={"tspan": 6, "cl": 0.9, "cl_end": 0.4})
    np.testing.assert_allclose(adapter.pso_confidences(m), [0.9, 0.775, 0.65, 0.525, 0.4])
    for end in (None, 0.9, 0.95):  # it never grows
        adapter.change_input(m, "PSO.cl_end", end)
        assert adapter.pso_confidences(m) == [0.9] * 5


@pytest.mark.parametrize("steps", [1, 2, 3])
def test_pso_with_few_steps_and_falling_confidence(mission, steps):
    m = adapter.set_algorithms(mission("indirect_1"), PSO={"tspan": steps, "cl_end": 0.4})
    assert adapter.run_island(m, "PSO").evaluations == 6 * steps


@pytest.mark.parametrize("end", [-0.1, 1.1])
def test_final_confidence_is_a_share(mission, end):
    with pytest.raises(ValueError, match="final_own_confidence"):
        adapter.set_algorithms(mission("indirect_1"), PSO={"cl": 0.9, "cl_end": end})
