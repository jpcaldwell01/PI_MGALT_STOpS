"""The models that islands learn with: network, inputs, regression, flow, and legs as numbers."""

import adapter
import numpy as np
import pytest

MISSIONS = ("indirect_1", "indirect_2", "indirect_5", "direct_2", "direct_2_onoff", "lt_indirect", "lt_direct")
MISSIONS += ("indirect_5_sides", "direct_2_sides")


def random_members(mission, name, count, seed=3):
    np.random.seed(seed)
    m = adapter.set_algorithms(mission(name), MBH={"N1_Outer": count})
    return m, adapter.generate_population(m, "MBH")


# ---- Network ------------------------------------------------------------------------- #


def error(net, inputs, targets):
    """What the training reduces, in double precision."""
    values = np.asarray(inputs, dtype=float)
    for i, (weights, biases) in enumerate(zip(net.weights, net.biases, strict=True)):
        values = values @ weights.astype(float) + biases.astype(float)
        if i < len(net.weights) - 1:
            values = values / np.sqrt(1 + values**2)
    return np.sum((values - targets) ** 2) / len(inputs) / 2


@pytest.mark.parametrize("sizes", [(3, 2), (3, 5, 2), (3, 6, 5, 2)])
def test_network_gradients_match_finite_differences(sizes):
    rng = np.random.default_rng(2)
    net, inputs, targets = adapter.new_network(sizes), rng.normal(size=(7, 3)), rng.normal(size=(7, 2))
    slopes, bias_slopes = net.gradients(inputs, targets)
    for parameters, gradients in ((net.weights, slopes), (net.biases, bias_slopes)):
        for values, gradient in zip(parameters, gradients, strict=True):
            for place in np.ndindex(values.shape):
                before = values[place]
                values[place] = before + 0.01
                above, step = error(net, inputs, targets), values[place]
                values[place] = before - 0.01
                below, step = error(net, inputs, targets), step - values[place]
                values[place] = before
                assert gradient[place] == pytest.approx((above - below) / step, abs=2e-4)


def test_network_learns_a_function():
    rng = np.random.default_rng(4)
    inputs = rng.uniform(-1, 1, (1500, 2))
    targets = np.stack((np.sin(3 * inputs[:, 0]) * inputs[:, 1], inputs[:, 0] ** 2), axis=1)
    net = adapter.new_network((2, 24, 24, 2))
    net.fit(inputs[:1000], targets[:1000], 150, rng)
    unseen = np.mean((net(inputs[1000:].astype(np.float32)) - targets[1000:]) ** 2)
    assert unseen < 0.01 * targets.var()


def test_network_training_is_repeatable():
    inputs = np.random.default_rng(0).normal(size=(100, 3))
    nets = [adapter.new_network((3, 8, 1)) for _ in range(2)]
    errors = [net.fit(inputs, inputs[:, :1] ** 2, 5, np.random.default_rng(1)) for net in nets]
    assert errors[0] == errors[1]
    np.testing.assert_array_equal(nets[0](inputs), nets[1](inputs))


@pytest.mark.parametrize("count", [0, 1, 3])
def test_network_accepts_few_examples(count):
    net = adapter.new_network((2, 4, 1))
    net.fit(np.ones((count, 2)), np.ones((count, 1)), 3, np.random.default_rng(1))
    assert np.isfinite(net(np.ones((1, 2)))).all()


def test_training_in_parts_takes_smaller_steps_towards_the_end():
    """Two calls that share the whole training move the weights less in the second one."""
    inputs = np.random.default_rng(0).normal(size=(256, 3))
    net, moves = adapter.new_network((3, 8, 1)), []
    for part in ((0, 0.01), (0.99, 1)):
        before = [w.copy() for w in net.weights]
        net.fit(inputs, inputs[:, :1] ** 2, 1, np.random.default_rng(1), part=part)
        moves.append(sum(np.abs(w - b).sum() for w, b in zip(net.weights, before, strict=True)))
    assert moves[1] < 0.3 * moves[0]


# ---- Inputs for the surrogate ------------------------------------------------------------ #


@pytest.mark.parametrize("name", MISSIONS)
def test_inputs_have_a_size_of_about_one(mission, name):
    m, members = random_members(mission, name, 100)
    inputs = adapter.encode(m, members)
    assert inputs.shape[0] == 100 and np.isfinite(inputs).all() and np.abs(inputs).max() <= 1 + 1e-5


def test_similar_angles_have_similar_inputs(mission):
    m, members = random_members(mission, "direct_1", 1)
    first, second = members[0].copy(), members[0].copy()
    first[2], second[2] = 0.5, 359.5
    a, b = adapter.encode(m, [first, second])
    assert np.abs(a - b).max() < 0.02


# ---- Regression -------------------------------------------------------------------------- #


def test_regression_finds_a_linear_function_with_and_without_a_network():
    rng = np.random.default_rng(4)
    inputs, weights = rng.normal(size=(300, 5)), rng.normal(size=5)
    for hidden in ((), (8,)):
        model = adapter.new_regression(hidden)
        model.fit(inputs[:200], 7 + inputs[:200] @ weights, 5)
        # The ridge makes the slopes a tenth too small
        assert np.corrcoef(model(inputs[200:]), inputs[200:] @ weights)[0, 1] > 0.99


def test_regression_with_a_network_learns_what_a_line_cannot():
    rng = np.random.default_rng(4)
    inputs = rng.uniform(-1, 1, (1500, 2))
    targets, errors = np.abs(inputs[:, 0]) + inputs[:, 1] ** 2, []
    for hidden in ((), (24, 24)):
        model = adapter.new_regression(hidden, copies=2)
        model.fit(inputs[:1000], targets[:1000], 100)
        errors.append(np.mean((model(inputs[1000:]) - targets[1000:]) ** 2))
    assert errors[1] < 0.2 * errors[0]


@pytest.mark.parametrize("hidden", [(), (8,)], ids=["linear", "network"])
@pytest.mark.parametrize("count", [1, 2, 5])
def test_regression_accepts_few_examples_and_constant_targets(count, hidden):
    model = adapter.new_regression(hidden, copies=2)
    inputs = np.random.default_rng(0).normal(size=(count, 3))
    model.fit(inputs, np.full(count, 7.0), 3)
    np.testing.assert_allclose(model(inputs), 7, rtol=1e-3)


# ---- Flow -------------------------------------------------------------------------------- #


def test_flow_draws_every_kind_of_answer_about_as_often_as_in_the_examples():
    """Two kinds of answers, the second one three times as often. Their average, 1, is no answer."""
    rng = np.random.default_rng(3)
    answers = np.where(rng.random((2000, 1)) < 0.75, 2.0, -2.0) + 0.1 * rng.normal(size=(2000, 1))
    flow = adapter.new_flow(0, 1)
    flow.fit(np.empty((2000, 0)), answers, 1500, rng)
    drawn = flow.draw(np.empty((1000, 0)), rng)
    assert np.mean(np.abs(np.abs(drawn) - 2) < 0.5) > 0.9
    assert np.mean(drawn > 0) == pytest.approx(0.75, abs=0.08)


def test_flow_answers_depend_on_the_question():
    """Both roots of a number."""
    rng = np.random.default_rng(3)
    questions = rng.uniform(1, 4, (3000, 1))
    flow = adapter.new_flow(1, 1, (48, 48))
    flow.fit(questions, np.sqrt(questions) * rng.choice([-1, 1], (3000, 1)), 2000, rng)
    asked = np.repeat([[1.5], [3.5]], 300, axis=0)
    drawn = flow.draw(asked, rng)
    assert np.median(np.abs(np.abs(drawn) - np.sqrt(asked))) < 0.1
    for part in (drawn[:300], drawn[300:]):
        assert 0.3 < np.mean(part > 0) < 0.7


def test_flow_survives_a_file(tmp_path):
    rng = np.random.default_rng(3)
    flow = adapter.new_flow(2, 3, (8, 8))
    flow.fit(rng.normal(size=(50, 2)), rng.normal(size=(50, 3)), 20, rng)
    flow.save(tmp_path / "flow.npz", origin="a test")
    questions = rng.normal(size=(5, 2))
    drawn = [
        f.draw(questions, np.random.default_rng(1)) for f in (flow, adapter.load_flow(tmp_path / "flow.npz", 2, 3))
    ]
    np.testing.assert_allclose(*drawn, rtol=1e-5)


@pytest.mark.parametrize("damage", ["version", "missing", "shape", "nan"])
def test_damaged_files_are_rejected(tmp_path, damage):
    flow, path = adapter.new_flow(2, 3, (8, 8)), tmp_path / "flow.npz"
    flow.save(path)
    with np.load(path) as file:
        arrays = dict(file)
    if damage == "version":
        arrays["version"] = 999
    elif damage == "missing":
        del arrays["weights_1"]
    elif damage == "shape":
        arrays["weights_0"] = arrays["weights_0"][:-1]
    else:
        arrays["biases_2"] = np.full_like(arrays["biases_2"], np.nan)
    np.savez(path, **arrays)
    with pytest.raises(ValueError, match="flow.npz"):
        adapter.load_flow(path, 2, 3)


# ---- Legs as numbers ----------------------------------------------------------------------- #


@pytest.mark.parametrize("name", ["indirect_1", "indirect_2", "indirect_5", "indirect_5_sides"])
def test_members_made_from_the_choices_of_others_are_the_same(mission, name):
    """What ``steer`` expects before each leg also agrees with the solver: planets, velocities and mass."""
    m, members = random_members(mission, name, 40)
    circumstances, choices, members = adapter.leg_examples(m, members)
    asked = []

    def draw(questions, rng):
        asked.append(questions)
        return choices[:, len(asked) - 1]

    made = adapter.steered(m, members, draw)
    np.testing.assert_allclose(np.stack(asked, axis=1), circumstances, atol=0.02)
    # Thrust that turns faster than ``FASTEST_TURN`` is slowed down
    assert np.mean(np.abs(made - members) < 0.01) > 0.995


def test_direct_solver_gets_the_thrust_of_the_indirect_one(mission):
    """The same choices, flown by both solvers, end in nearly the same place. The direct one has 30 steps per leg."""
    indirect, members = random_members(mission, "indirect_2", 30)
    spec = {**mission("indirect_2").spec, "solver": adapter.DIRECT}
    direct = adapter.set_algorithms(adapter.build_mission(spec))
    _, choices, members = adapter.leg_examples(indirect, members)
    calls = iter(range(2))
    flown = np.zeros((len(members), len(direct.low)))
    for leg in range(2):
        flown[:, direct.departure_index(leg)] = members[:, indirect.departure_index(leg)]
        flown[:, direct.tof_index(leg)] = members[:, indirect.tof_index(leg)]
    flown[:, direct.control_indices(0)[0] - 1] = members[:, indirect.control_indices(0)[0] - 1]  # periapsis
    flown = adapter.steered(direct, flown, lambda questions, rng: choices[:, next(calls)])
    gaps = [adapter.gaps_of(m, x) for m, x in ((indirect, members), (direct, flown))]
    radius = [np.abs(g[:, 0]) for g in gaps]
    assert np.median(np.abs(gaps[1][:, 0] - gaps[0][:, 0])) < 0.05 * np.median(radius[0])
