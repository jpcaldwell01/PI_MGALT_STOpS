"""The models that learn from evaluations: network, inputs, archive and predictions."""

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


def test_network_input_gradients_match_finite_differences():
    net, inputs = adapter.new_network((3, 6, 5, 2)), np.random.default_rng(2).normal(size=(4, 3)).astype(np.float32)
    values, gradient = net.hidden_gradient(inputs)
    np.testing.assert_allclose(values, net.hidden(inputs), rtol=1e-6)
    for i in range(3):
        step = np.zeros(3, np.float32)
        step[i] = 0.01
        numeric = (net.hidden(inputs + step) - net.hidden(inputs - step)) / 0.02
        np.testing.assert_allclose(gradient[:, i], numeric, atol=1e-3)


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


# ---- Inputs of the networks -------------------------------------------------------------- #


@pytest.mark.parametrize("name", MISSIONS)
def test_inputs_have_a_size_of_about_one(mission, name):
    m, members = random_members(mission, name, 100)
    inputs = adapter.encode(m, members)
    assert len(inputs) == m.legs
    for leg in inputs:
        assert leg.shape[0] == 100 and np.isfinite(leg).all() and np.abs(leg).max() <= 1 + 1e-5


def test_similar_angles_have_similar_inputs(mission):
    m, members = random_members(mission, "direct_1", 1)
    first, second = members[0].copy(), members[0].copy()
    first[2], second[2] = 0.5, 359.5
    a, b = (adapter.encode(m, [x])[0] for x in (first, second))
    assert np.abs(a - b).max() < 0.02


@pytest.mark.parametrize("name", MISSIONS)
def test_input_gradients_match_finite_differences(mission, name):
    """Also that later departures follow from the launch and the flight times."""
    m, members = random_members(mission, name, 3)
    middle = (m.low + m.high) / 2 + 0.3 * (members - (m.low + m.high) / 2)
    members = adapter.chained(m, middle)
    departures = [m.departure_index(leg) for leg in range(1, m.legs)]
    for leg, inputs in enumerate(adapter.encode(m, members)):
        size = inputs.shape[1]
        every_input = np.broadcast_to(np.eye(size), (len(members), size, size))
        gradient = adapter.encoding_gradient(m, members, leg, every_input)
        for gene in range(len(m.low)):
            step = 0.001 * (m.high[gene] - m.low[gene])
            if gene in departures or step == 0 or gene in adapter.switches(m):
                continue
            moved = [members.copy(), members.copy()]
            moved[0][:, gene] += step
            moved[1][:, gene] -= step
            above, below = (adapter.encode(m, adapter.chained(m, x))[leg] for x in moved)
            numeric = (above - below) / 2 / 0.001  # for a change over the whole range
            np.testing.assert_allclose(gradient[:, :, gene] * step / 0.001, numeric, atol=0.02, rtol=0.05)


# ---- Archive ------------------------------------------------------------------------------ #


@pytest.mark.parametrize("name", MISSIONS)
def test_archive_gaps_make_up_the_cost(mission, name):
    m, members = random_members(mission, name, 5)
    store = adapter.new_archive(m)
    costs = adapter.archive_members(store, m, members)
    np.testing.assert_allclose(store.costs, np.sort(costs))
    np.testing.assert_allclose(adapter.new_gap_model(m).costs(store.members, store.gaps), store.costs, rtol=1e-9)


def test_archive_keeps_the_best_different_members(mission):
    m, members = random_members(mission, "indirect_1", 30)
    store = adapter.new_archive(m, capacity=10)
    for part in (members[:20], members[10:], members[:5]):
        adapter.archive_members(store, m, part)
    costs = adapter.archive_members(adapter.new_archive(m), m, members)
    np.testing.assert_array_equal(store.costs, np.sort(costs)[:10])
    np.testing.assert_allclose(store.members, members[np.argsort(costs)[:10]], atol=1e-9)


def test_archive_leaves_failures_out(mission):
    m, members = random_members(mission, "indirect_1", 2)
    store = adapter.new_archive(m)
    adapter.archive_failure(store, members[0])
    assert len(store) == 0
    adapter.archive_members(store, m, members)
    adapter.archive_failure(store, members[0])
    assert len(store) == 2 and np.isfinite(store.gaps).all()


# ---- Model of the solver --------------------------------------------------------------------- #


@pytest.mark.parametrize("hidden", [(), (24, 24)], ids=["linear", "network"])
@pytest.mark.parametrize("name", ["indirect_1", "direct_2"])
def test_model_ranks_unseen_neighbours_of_a_member(mission, name, hidden):
    m, start = random_members(mission, name, 1)
    spread = 0.03 * (m.high - m.low)
    members = adapter.chained(m, start + spread * np.random.default_rng(1).uniform(-1, 1, (500, len(m.low))))
    store = adapter.new_archive(m)
    adapter.archive_members(store, m, members[:400])
    model = adapter.new_gap_model(m, hidden)
    model.fit(store.members, store.gaps, 30)
    unseen = members[400:]
    costs = adapter.archive_members(adapter.new_archive(m), m, unseen)
    assert adapter.rank_correlation(model.costs(unseen, model.gaps(unseen)), costs) > 0.9


@pytest.mark.parametrize("hidden", [(), (8, 8)], ids=["linear", "network"])
@pytest.mark.parametrize("name", ["indirect_2", "direct_2", "lt_indirect"])
def test_model_gradients_match_finite_differences(mission, name, hidden):
    m, members = random_members(mission, name, 60)
    store = adapter.new_archive(m)
    adapter.archive_members(store, m, members)
    model = adapter.new_gap_model(m, hidden)
    model.fit(store.members, store.gaps, 20)
    middle = adapter.chained(m, (m.low + m.high) / 2 + 0.3 * (members[:2] - (m.low + m.high) / 2))
    gaps, gradients = model.gaps_and_gradients(middle)
    np.testing.assert_allclose(gaps, model.gaps(middle), rtol=1e-3, atol=0.1)
    ranges = m.high - m.low
    largest = np.abs(gradients * ranges).max()
    for gene in (0, 1, 2, len(m.low) - 1):
        moved = [middle.copy(), middle.copy()]
        moved[0][:, gene] += 0.005 * ranges[gene]
        moved[1][:, gene] -= 0.005 * ranges[gene]
        above, below = (model.gaps(adapter.chained(m, x)) for x in moved)
        np.testing.assert_allclose(gradients[..., gene] * ranges[gene], (above - below) / 0.01, atol=0.02 * largest)


@pytest.mark.parametrize("hidden", [(), (8,)], ids=["linear", "network"])
@pytest.mark.parametrize("count", [1, 2, 5])
def test_model_accepts_few_examples_and_constant_targets(mission, count, hidden):
    m, members = random_members(mission, "indirect_2", count)
    model = adapter.new_gap_model(m, hidden)
    model.fit(members, np.full((count, 2, 4), 7.0), 3)
    np.testing.assert_allclose(model.gaps(members), 7, rtol=1e-3)
    model.fit(members, np.zeros((count, 2, 4)), 3)
    np.testing.assert_allclose(model.gaps(members), 0, atol=1e-3)
    assert np.isfinite(model.gaps_and_gradients(members)[1]).all()


def test_model_does_not_depend_on_the_number_of_threads(mission):
    m, members = random_members(mission, "indirect_5", 80)
    store = adapter.new_archive(m)
    adapter.archive_members(store, m, members)
    predictions = []
    for workers in (1, 4):
        model = adapter.new_gap_model(m, workers=workers)
        model.fit(store.members, store.gaps, 3)
        predictions.append(model.gaps(members))
    np.testing.assert_array_equal(*predictions)


@pytest.mark.parametrize(
    "predicted, costs, expected",
    [([1, 2, 3], [10, 20, 1e9], 1), ([3, 2, 1], [1, 2, 3], -1), ([1, 1, 1], [1, 2, 3], 0), ([1], [1], 0)],
)
def test_rank_correlation(predicted, costs, expected):
    assert adapter.rank_correlation(np.array(predicted), np.array(costs)) == pytest.approx(expected)
