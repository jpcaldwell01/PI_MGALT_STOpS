"""The solvers must reproduce the trajectories stored before the refactoring."""
import adapter
import numpy as np
import pytest
from compare import assert_trajectory_matches
from reference_data import TRAJECTORIES

MEMBERS = [(name, m) for name, group in TRAJECTORIES.items() for m in group["members"]]


@pytest.mark.parametrize("name, member", MEMBERS, ids=[m["id"] for _, m in MEMBERS])
def test_trajectory_matches_reference(mission, name, member):
    result = adapter.evaluate(mission(TRAJECTORIES[name]["spec"]), member["member"])

    assert_trajectory_matches(result, member[adapter.REFERENCE_VARIANT])
    np.testing.assert_allclose(result.dates, member["dates"], rtol=0, atol=1e-8)          # days
    np.testing.assert_allclose(result.member, member["member_after"], rtol=1e-12, atol=1e-12)


def test_reference_covers_both_solvers_and_all_transfer_counts():
    covered = {(g["spec"]["solver"], len(g["spec"]["bodies"]) - 1) for g in TRAJECTORIES.values()}
    assert covered == {(s, n) for s in (adapter.INDIRECT, adapter.DIRECT) for n in (1, 2, 5)}


def test_demo_best_solution_cost(mission):
    """The best member a full demo_short run printed (rounded to 9 digits), cost about 91,500."""
    best = next(m for _, m in MEMBERS if m["id"] == "indirect_2-good_0")
    assert adapter.evaluate(mission("indirect_2"), best["member"]).cost == pytest.approx(91_485, rel=1e-3)
