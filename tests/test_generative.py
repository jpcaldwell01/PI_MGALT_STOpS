"""The generative island. The promises it shares with the other islands are in test_algorithms.py."""

import subprocess
import sys

import adapter
import numpy as np
import pytest

CLOSED = 1  # highest cost within the tolerances


def generative_mission(mission, name="indirect_1", islands=("GENERATIVE",), migrations=0, **changes):
    return adapter.set_algorithms(mission(name), islands=islands, migrations=migrations, GENERATIVE=changes)


def test_trained_network_is_small_and_proposes_possible_choices():
    flow = adapter.trained_flow()
    assert flow is adapter.trained_flow()  # read once
    assert sum(w.size for w in flow.network.weights) < 100_000
    mean, spread = flow.question_scale
    rng = np.random.default_rng(5)
    answers = flow.draw(mean + spread * rng.normal(size=(200, adapter.CIRCUMSTANCES)), rng)
    assert answers.shape == (200, adapter.CHOICES) and np.isfinite(answers).all()
    thrust = flow.draw(np.tile(mean, (100, 1)), rng)[:, :8]
    assert np.ptp(thrust, axis=0).min() > 1  # not always the same one


@pytest.mark.parametrize("name", ["indirect_1", "indirect_2", "lt_direct_solar"])
def test_trained_proposals_end_closer_to_the_planets_than_random_members(mission, name):
    m = generative_mission(mission, name, trained=True, learned=0.0)
    random = adapter.set_algorithms(mission(name), islands=("LM",), LM={"turn_rate": None})
    costs = [
        np.quantile([adapter.evaluate(m, x).cost for x in adapter.new_starts(at, island, 150)], 0.1)
        for at, island in ((m, "GENERATIVE"), (random, "LM"))
    ]
    assert costs[0] < 0.6 * costs[1]  # of the best tenth


def two_families(m, count=30):
    """Closed members with a launch either early and steered one way, or late and steered the other way."""
    members = adapter.generate_population(adapter.set_algorithms(m, islands=("LM",), LM={"Npop": count}), "LM")
    late = np.arange(len(members)) % 2 == 0
    spread = 0.02 * np.random.default_rng(1).random(len(members))
    members[:, 0] = m.low[0] + np.where(late, 0.9, 0.1 + spread) * (m.high - m.low)[0]
    members[:, 1] = np.where(late, 0.8, -0.8) + spread
    return members


def test_model_of_the_run_proposes_members_of_every_family_that_has_closed(mission):
    m = generative_mission(mission, trained=False, learned=1.0, hidden=(32, 32), training=1500)
    members = two_families(m)
    adapter.add_experience(m, members, members, np.full(len(members), 0.5))
    new = adapter.new_starts(m, "GENERATIVE", 100)
    late = (new[:, 0] - m.low[0]) / (m.high - m.low)[0] > 0.5
    assert 0.25 < late.mean() < 0.75
    assert np.mean((new[:, 1] > 0) == late) > 0.9  # dates and thrust belong together


def test_model_of_the_run_ignores_descents_that_have_not_closed(mission):
    m = generative_mission(mission, trained=False, learned=1.0)
    members = two_families(m)
    adapter.add_experience(m, members, members, np.full(len(members), 1e6))
    share = (adapter.new_starts(m, "GENERATIVE", 100)[:, 0] - m.low[0]) / (m.high - m.low)[0]
    assert np.mean(np.abs(share - 0.5) < 0.3) > 0.4  # launches between the two families


def test_angles_of_proposals_are_angles(mission):
    """Members of the direct solver around 0 deg: proposals lie on both sides, and not in between at 180 deg."""
    m = generative_mission(mission, "lt_direct", trained=False, learned=1.0, hidden=(16,), training=300)
    members = adapter.generate_population(m, "GA")
    members = np.repeat(members, 5, axis=0)
    members[:, 2] = np.random.default_rng(2).normal(0, 10, len(members)) % 360
    adapter.add_experience(m, members, members, np.zeros(len(members)))
    angles = adapter.new_starts(m, "GENERATIVE", 50)[:, 2]
    assert (angles >= 0).all() and (angles < 360).all()
    assert np.mean(np.minimum(angles, 360 - angles) < 60) > 0.8


@pytest.mark.parametrize("trained", [False, True])
def test_island_closes_the_gaps(mission, trained):
    m = generative_mission(mission, Npop=10, Ngen=60, candidates=10, patience=6, trained=trained)
    assert adapter.run_island(m, "GENERATIVE").costs[0] < CLOSED


def test_island_learns_from_trajectories_that_other_islands_have_closed(mission):
    """Both from the descents of LM, and from a solution that it is given at a migration."""
    m = generative_mission(mission, islands=("LM", "GENERATIVE"), migrations=1, Npop=3, Ngen=10)
    m = adapter.set_algorithms(m, islands=("LM", "GENERATIVE"), LM={"Npop": 10, "Ngen": 100, "candidates": 10})
    result, _ = adapter.run_with_progress(m)
    closed = result.islands[0][0].members[0]
    starts, _, costs = adapter.experience(m) if m.problem is result.problem else result.problem.experience.descents()
    assert np.sum(costs < CLOSED) > 1
    assert np.any(np.all(np.isclose(starts, closed, rtol=0, atol=1e-6), axis=1))


def test_failed_integrations_do_not_stop_the_island(mission):
    m = generative_mission(mission, Npop=10, Ngen=40, patience=2, training=50)
    with adapter.failing_integrations(lambda i: i % 3 == 0):
        result = adapter.run_island(m, "GENERATIVE")
    assert np.isfinite(result.members).all()


@pytest.mark.parametrize(
    "changes",
    [{"Ngen": 0}, {"training": 0}, {"learned": -0.1}, {"trained": "yes"}, {"hidden": (0,)}, {"hops": -1}],
)
def test_options_that_cannot_work_are_rejected(mission, changes):
    with pytest.raises(ValueError, match="GENERATIVE"):
        generative_mission(mission, **changes)


@pytest.mark.slow
def test_trained_network_can_be_made_again(tmp_path):
    """The script with few missions. About one in eight closes, and without any there is nothing to learn from."""
    script, output = adapter.REPO_ROOT / "tools" / "train_generator.py", tmp_path / "new.npz"
    sizes = ["--missions", "40", "20", "--hidden", "8", "--steps", "20", "--jobs", "2"]
    done = subprocess.run(
        [sys.executable, script, tmp_path, *sizes, "--output", output],
        env=adapter.command_environment(),
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr
    flow = adapter.load_flow(output, adapter.CIRCUMSTANCES, adapter.CHOICES)
    assert flow.hidden == (8,)
