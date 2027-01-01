"""The goal 'propellant': which trajectory is better, and the second stage that lowers the propellant."""

import adapter
import numpy as np
import pytest
from missions import SPECS

CLOSED, OPEN = 0.0, 5.0  # tolerances between the arcs of a made-up trajectory

# The direct missions with two legs, but with few segments to be quick
SHORT = {name: adapter.with_segments(SPECS[name], 12) for name in ("direct_2", "direct_2_flow", "direct_2_onoff")}


def propellant_mission(mission, name="direct_2_flow", islands=("LM",), migrations=0, **changes):
    options = {"Npop": 8, "Ngen": 40, "candidates": 5, **changes}
    m = adapter.set_algorithms(mission(SHORT.get(name, name)), islands=islands, migrations=migrations, LM=options)
    return adapter.change_goal(m, "propellant", starts=2)


def closed_member(m):
    """A trajectory with small gaps from the first short search that finds one."""
    for _ in range(30):
        member = adapter.run_island(m, "LM").members[0]
        if adapter.gap_cost(m, member) <= 1e-3:
            return member
    raise AssertionError("no search has closed a trajectory")


# ---- Order --------------------------------------------------------------------------------- #


def test_closed_trajectories_come_first_and_then_those_that_burn_least(mission):
    m = propellant_mission(mission)
    gaps, burned = [OPEN, CLOSED, CLOSED, 20.0, 0.9, 1.1], [0.1, 0.4, 0.3, 0.05, 0.2, 0.01]
    scores = adapter.scores_of(m, gaps, burned)
    assert list(np.argsort(scores)) == [4, 2, 1, 5, 0, 3]
    assert scores[[1, 2, 4]] == pytest.approx([0.4, 0.3, 0.2])
    assert scores[[5, 0, 3]] == pytest.approx([1.1**2, OPEN**2, 20.0**2])


def test_a_flight_that_burns_more_than_its_mass_is_not_closed(mission):
    scores = adapter.scores_of(propellant_mission(mission), [CLOSED, OPEN], [1.2, 0.1])
    assert scores[0] >= 1


@pytest.mark.parametrize("goal", ["cost", "propellant"])
def test_a_trajectory_is_closed_up_to_the_tolerances(mission, goal):
    """A gap of one tolerance costs 1, which is the limit. What it burns only counts from the whole mass on."""
    m = adapter.change_goal(propellant_mission(mission), goal)
    assert adapter.is_closed(m, gap=0.999, burned=0.1)
    assert not adapter.is_closed(m, gap=1.001, burned=0.1)
    assert adapter.is_closed(m, gap=CLOSED, burned=0.999)
    assert not adapter.is_closed(m, gap=CLOSED, burned=1.0)


def test_flight_time_does_not_count_for_closing(mission):
    m = propellant_mission(mission, "lt_indirect")
    assert adapter.is_closed(m, gap=0.999, burned=0.1, cost=50.0)
    assert not adapter.is_closed(m, gap=1.001, burned=0.1, cost=50.0)


def test_difference_from_the_wanted_flight_time_does_not_open_a_trajectory(mission):
    """The cost of the forward shooting solvers counts it too, and so can be above 1 for arcs that meet."""
    m = propellant_mission(mission, "lt_indirect")
    assert adapter.scores_of(m, [CLOSED], [0.2], cost=3.0) == pytest.approx([0.2])
    assert adapter.scores_of(m, [OPEN], [0.2], cost=3.0 + OPEN**2) == pytest.approx([3.0 + OPEN**2])


def test_legs_follow_the_same_order(mission):
    """A leg is closed if its gaps cost no more than half of 1, as there are two legs."""
    m = propellant_mission(mission)
    legs = adapter.leg_scores_of(m, [[CLOSED, OPEN], [0.8, CLOSED], [0.6, OPEN]], [0.1, 0.3])
    assert legs == pytest.approx(np.array([[0.05, OPEN**2], [0.64, 0.15], [0.05, OPEN**2]]))


def test_goal_cost_scores_are_the_costs(mission):
    m = adapter.set_algorithms(mission("direct_2_flow"), islands=("LM",))
    assert adapter.scores_of(m, [CLOSED, OPEN], [0.5, 0.1]) == pytest.approx([0, OPEN**2])


def test_small_gaps_come_before_less_propellant(mission):
    """A flight at the edge of the tolerances saves propellant that it would need to really arrive."""
    m = propellant_mission(mission)
    gaps, burned = [0.99, 0.05, 0.2, 0.01, OPEN], [0.10, 0.14, 0.12, 0.15, 0.05]
    order, accurate = adapter.best_first(m, gaps, burned)
    assert list(order) == [1, 3, 0, 2, 4]
    assert list(accurate) == [False, True, False, True, False]


def test_second_stage_closes_what_only_just_closes(mission):
    """Members at the edge of the tolerances burn less than is possible with small gaps, but are not the result."""
    m = propellant_mission(mission, Npop=10, Ngen=60)
    member = closed_member(m)
    edge = adapter.edge_of_the_tolerances(m, member)
    assert 0.5 < adapter.gap_cost(m, edge) <= 1
    improved, _ = adapter.save_propellant(m, edge[None])
    assert adapter.gap_cost(m, improved[0]) < 0.01


def test_steps_with_large_gaps_do_not_count(mission, monkeypatch):
    """SLSQP passes through open trajectories that burn less. None of them may be kept."""
    m = propellant_mission(mission, Npop=10, Ngen=60)
    gaps, savings = zip(
        *(adapter.kept_by_second_stage(m, closed_member(m), monkeypatch) for _ in range(3)), strict=True
    )
    assert max(gaps) < 0.01 and max(savings) > 0


@pytest.mark.parametrize("island", ["GA", "DE", "PSO", "MBH", "LM", "SURROGATE", "GENERATIVE"])
def test_every_island_returns_and_shares_by_that_order(mission, island):
    """Every member closes with these tolerances, so all islands have to sort by propellant alone."""
    m = adapter.set_algorithms(mission("lt_direct"), islands=(island, "GA"), migrations=1)
    m = adapter.change_goal(adapter.loosen_tolerances(m, 1e9), "propellant")
    selected = adapter.empty_selection(m)
    result = adapter.run_island(m, island, selected, 0)
    burned = [1 - adapter.evaluate(m, member).forward_end[-1, 4] / m.config.thrust.mass for member in result.members]
    assert result.costs == pytest.approx(burned)
    assert (np.diff(result.costs) > 0).all()
    assert adapter.shared_solutions(selected, 0, 0).costs[0] == result.costs[0]


# ---- Derivatives --------------------------------------------------------------------------- #


@pytest.mark.parametrize("name", ["direct_2_flow", "direct_2", "indirect_2", "lt_direct", "direct_2_solar"])
def test_derivatives_count_the_mass_that_every_variable_saves(mission, name):
    """Against central differences for one variable at a time. Those of the dates are one-sided and less exact."""
    slopes, one_by_one, dates = adapter.propellant_slopes(propellant_mission(mission, name))
    errors, sizes = np.abs(slopes - one_by_one), np.abs(one_by_one)
    assert (errors[:, ~dates] < 1e-3 * sizes.max(axis=1, keepdims=True)).all()
    assert errors[:, dates].max() < 0.1 * sizes.max()


# ---- Second stage -------------------------------------------------------------------------- #


@pytest.mark.parametrize(
    "name", ["direct_2_flow", "direct_2", "direct_2_onoff", "indirect_1", "lt_direct_onoff", "lt_indirect"]
)
def test_second_stage_burns_less_and_stays_closed(mission, name):
    """For all four solvers, and for engines with a throttle, with full flow at any thrust, and with switches."""
    m = propellant_mission(mission, name, Npop=10, Ngen=60)
    if name == "direct_2_onoff":  # LM seldom closes this one, as it cannot move switches, but the second stage does
        starts = adapter.run_island(m, "LM").members[:5]
    else:
        starts = np.array([closed_member(m), adapter.run_island(m, "LM").members[0]])
    improved, _ = adapter.save_propellant(m, starts)
    before, after = adapter.scores(m, starts), adapter.scores(m, improved)
    open_before = np.array([adapter.gap_cost(m, member) > 0.01 for member in starts])  # closing them can cost some
    assert ((after <= before + 1e-9) | open_before).all() and after.min() < 1
    if "direct_2" in name or "onoff" in name:  # the engine of the indirect solvers never stops, so they gain little
        assert after.min() < before.min() - 0.002
    assert (improved >= m.low - 1e-9).all() and (improved <= m.high + 1e-9).all()
    assert np.isin(improved[:, adapter.switches(m)], (0, 1)).all()


@pytest.mark.parametrize("name", ["indirect_1", "lt_indirect", "direct_2_flow"])
def test_second_stage_never_burns_more(mission, name):
    """Than members with small gaps. Those that are open or only just closed may need more once they are closed."""
    m = propellant_mission(mission, name, Npop=10, Ngen=60)
    closed = closed_member(m)
    members = []
    for size in (1e-7, 1e-6, 1e-5, 1e-4):
        for _ in range(3):
            members.append(
                np.clip(closed + size * (m.high - m.low) * np.random.uniform(-1, 1, len(closed)), m.low, m.high)
            )
    improved, _ = adapter.save_propellant(m, np.array(members))
    small_gaps = np.array([adapter.gap_cost(m, member) <= 0.01 for member in members])
    less = adapter.scores(m, improved) <= adapter.scores(m, np.array(members)) + 1e-12
    assert small_gaps.any() and less[small_gaps].all()
    assert all(adapter.gap_cost(m, member) <= 0.01 for member, saves in zip(improved, less, strict=True) if not saves)


def test_engine_with_full_flow_stops_in_some_segments(mission):
    m = propellant_mission(mission, "direct_2", Npop=10, Ngen=60)
    improved, _ = adapter.save_propellant(m, adapter.run_island(m, "LM").members[:1])
    thrust = np.concatenate([improved[0][genes][::2] for genes in adapter.steering_genes(m)])
    assert adapter.scores(m, improved)[0] < 1
    assert 2 <= np.count_nonzero(thrust == 0) < len(thrust)


def test_failed_integrations_do_not_stop_the_second_stage(mission):
    m = propellant_mission(mission)
    members = adapter.generate_population(m, "GA")[:2]
    with adapter.failing_integrations(lambda member: True):
        improved, _ = adapter.save_propellant(m, members)
    assert improved.shape == members.shape


# ---- Whole runs ---------------------------------------------------------------------------- #


def test_run_returns_the_least_propellant_and_faster_choices(mission):
    result, events = adapter.run_with_progress(propellant_mission(mission, "direct_2_flow", ("DE", "LM"), 1, Ngen=30))
    found = min(island.costs[0] for migration in result.islands for island in migration)
    burned, days = (np.array([getattr(c, name) for c in result.choices]) for name in ("propellant", "flight_time"))
    assert result.best.cost <= 1 and result.best.propellant == burned[0] <= found
    assert (np.diff(burned) > 0).all() and (np.diff(days) < 0).all()
    assert all(choice.cost <= 1 and choice.legs for choice in result.choices)
    assert result.evaluations > sum(island.evaluations for migration in result.islands for island in migration)

    second = [event for event in events if event.algorithm == "PROPELLANT"]
    assert second == events[-3:] and [(event.step, event.steps) for event in second] == [(0, 2), (1, 2), (2, 2)]
    assert second[0].best_score == found and second[0].evaluations == 0
    assert second[-1].evaluations == result.second_stage_evaluations
    assert second[-1].best_score == second[-1].best_trajectory().propellant >= burned[0]


def test_serial_and_parallel_runs_give_the_same_trajectories(mission):
    serial = propellant_mission(mission, "direct_2", Ngen=40)
    parallel = adapter.set_parallel(serial, True)
    results = []
    for m in (serial, parallel):
        np.random.seed(1)
        results.append(adapter.run_with_progress(m))
    (one, _), (other, events) = results
    second = [event for event in events if event.algorithm == "PROPELLANT"]
    assert [event.step for event in second] == list(range(len(second))) and len(second) > 2
    assert second[-1].evaluations == other.second_stage_evaluations
    assert [c.member.tolist() for c in one.choices] == [c.member.tolist() for c in other.choices]
    assert one.choices and one.evaluations == other.evaluations


def test_second_stage_stops_at_once(mission, monkeypatch):
    """After Ctrl+C, which comes here while the first result is told, the threads do not finish their work."""
    m = mission("direct_2")
    middle = (m.low + m.high) / 2
    evaluations, solve = [], adapter.propellant.solve
    monkeypatch.setattr(adapter.propellant, "solve", lambda *args: evaluations.append(1) or solve(*args))
    for name in ("STEPS", "CLOSING_STEPS", "SWITCHING_TRIES"):  # a short second stage is enough
        monkeypatch.setattr(adapter.propellant, name, 2)

    def interrupt(progress):
        if progress.step:
            stopped.append(len(evaluations))
            raise KeyboardInterrupt

    stopped = []
    with pytest.raises(KeyboardInterrupt):
        adapter.propellant.save_propellant(m.problem, np.array([middle] * 12), 2, interrupt)
    assert len(evaluations) - stopped[0] <= 4  # two threads, each at most in one evaluation and its next


def test_run_without_a_closed_trajectory_says_so(mission, caplog):
    """Nothing closes here: the engine is far too weak."""
    m = adapter.set_algorithms(mission("direct_2_flow"), islands=("GA",), migrations=0)
    m = adapter.change_goal(m, "propellant", starts=1)
    m.config.thrust.thrust = (0, 1e-6)
    result = adapter.run_logged(m)
    assert not result.choices and result.best.cost > 1
    assert result.best.cost <= result.islands[0][0].costs[0]
    assert "No trajectory is closed" in caplog.text
    assert "NOT CLOSED" in adapter.format_report(result)


def test_report_lists_the_choices(mission):
    result, _ = adapter.run_with_progress(propellant_mission(mission))
    text = adapter.format_report(result)
    assert "closed, least propellant" in text
    assert ("Choices between propellant and flight time" in text) == (len(result.choices) > 1)


# ---- Options ------------------------------------------------------------------------------- #


@pytest.mark.parametrize(
    "name, goal, thrust, margins, message",
    [
        ("direct_2", "fuel", {}, None, "goal must be one of"),
        ("direct_2", "propellant", {"mass_flow": 0.0}, None, "mass flow above zero"),
        ("indirect_2", "propellant", {}, [(0, 0), (0, 0)], "flight times are fixed"),
        ("direct_2", "propellant", {"thrust": (1.0, 2.26)}, [(0, 0), (0, 0)], "flight times are fixed"),
    ],
)
def test_goals_that_cannot_work_are_rejected(mission, name, goal, thrust, margins, message):
    with pytest.raises(ValueError, match=message):
        adapter.mission_with(mission(name), goal=goal, thrust=thrust, time_margins=margins)


def test_goals_that_can_work_are_accepted(mission):
    fixed = [(0, 0), (0, 0)]
    adapter.mission_with(mission("direct_2"), goal="propellant", thrust={}, time_margins=fixed)
    adapter.mission_with(mission("direct_2_flow"), goal="propellant", thrust={"thrust": (1, 2)}, time_margins=fixed)
    adapter.mission_with(mission("indirect_2_solar"), goal="propellant", thrust={}, time_margins=fixed)


@pytest.mark.parametrize("name", ["starts", "choices"])
def test_second_stage_needs_at_least_one(mission, name):
    with pytest.raises(ValueError, match=name):
        adapter.change_goal(mission("direct_2"), "propellant", **{name: 0})


def test_throttled_preset_is_the_same_engine_with_less_flow_at_less_thrust():
    full, throttled = adapter.thrust_preset("Yam-GALLOP"), adapter.thrust_preset("Yam-GALLOP-throttled")
    assert throttled.full_mass_flow == pytest.approx(full.full_mass_flow, rel=1e-3)
    assert (throttled.mass, throttled.thrust, throttled.segments) == (full.mass, full.thrust, full.segments)


def test_command_line_takes_the_goal(capsys):
    adapter.command_line(["run", "tiny", "--seed", "1", "--no-plots", "--quiet", "--goal", "propellant"])
    assert "Goal Propellant" in capsys.readouterr().out
