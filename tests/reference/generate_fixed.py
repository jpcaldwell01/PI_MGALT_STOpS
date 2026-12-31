"""How the values of the bug-fix variants in trajectories.json and helpers.json were made.

It ran once per patch, in a copy of commit 537bdaf with the tests of commit f52d0c3 and the
patches in ``patches/`` applied up to and including that of the variant:

    PYTHONPATH=.:tests python generate_fixed.py OUTPUT.json

It evaluates every stored member. Those that moved out of the range of the values the tests
compared with before (see VARIANTS in tests/reference_data.py) were stored. See README.md.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, "tests/reference")
import adapter  # noqa: E402
import generate_reference as original  # noqa: E402
import numpy as np  # noqa: E402

FIX_ORBIT3D_IN_FILE = False    # patch 1 already corrects it


def entry_for(mission, x):
    original.use(None, FIX_ORBIT3D_IN_FILE)
    value = adapter.evaluate(mission, x)
    original.use(original.TIGHT, FIX_ORBIT3D_IN_FILE)
    tight = adapter.evaluate(mission, x)
    original.use(original.TIGHTER, FIX_ORBIT3D_IN_FILE)
    tighter = adapter.evaluate(mission, x)
    original.use()
    return {"value": original.as_json(value), "tight": original.as_json(tighter),
            "cost_error": abs(value.cost / tighter.cost - 1),
            "tight_uncertainty": abs(tight.cost / tighter.cost - 1)}


def main(output):
    here = Path("tests/reference")
    out = {"trajectories": {}, "match_cost": [], "gravity_assist": []}
    for name, group in json.loads((here / "trajectories.json").read_text())["missions"].items():
        mission = adapter.build_mission(group["spec"])
        for member in group["members"]:
            out["trajectories"][member["id"]] = entry_for(mission, np.array(member["member"]))
            print(member["id"], out["trajectories"][member["id"]]["tight"]["cost"], flush=True)
    for case in json.loads((here / "helpers.json").read_text())["match_cost"]:
        total, legs = adapter.match_cost(adapter.build_mission(case["spec"]),
                                         *(case[k] for k in ("radius", "angle", "v_rad", "v_tan", "time")))
        out["match_cost"].append({"total": float(total), "legs": np.ravel(legs).tolist()})
    for case in json.loads((here / "helpers.json").read_text())["gravity_assist"]:
        after = adapter.gravity_assist(adapter.build_mission(case["spec"]),
                                       *(case[k] for k in ("body", "r", "v", "v_spacecraft", "coefficient")))
        out["gravity_assist"].append({k: np.ravel(v).tolist() for k, v in after.items()})
    Path(output).write_text(json.dumps(out))


if __name__ == "__main__":
    main(sys.argv[1])
