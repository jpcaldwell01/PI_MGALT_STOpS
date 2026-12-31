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


def plain(values):
    return {k: np.asarray(v).tolist() for k, v in values.items()}


def planet_table(case):
    r, v, _ = adapter.planet_table(case["bodies"], case["tspan"])
    return {"r": r[:, case["columns"]].tolist(), "v": v[:, case["columns"]].tolist(),
            "r_sum": r.sum(axis=1).tolist(), "v_sum": v.sum(axis=1).tolist()}


def body_state(mission, case):
    out = {}
    for name, tolerance in (("value", None), ("tight", original.TIGHTER)):
        original.use(tolerance, FIX_ORBIT3D_IN_FILE)
        out[name] = np.concatenate(adapter.body_state(mission, case["jd"], case["body"])).tolist()
    original.use()
    return out


def match_cost(mission, case):
    total, legs = adapter.match_cost(mission, *(case[k] for k in ("radius", "angle", "v_rad", "v_tan", "time")))
    return {"total": float(total), "legs": np.ravel(legs).tolist()}


HELPERS = {
    "body_state": body_state,
    "initial_conditions": lambda m, case: plain(adapter.initial_conditions(m, case["jd"], case["body"])),
    "flyby_arrival_conditions": lambda m, case: plain(adapter.flyby_arrival_conditions(
        m, *(case[k] for k in ("jd", "body", "tof_days", "mass", "control")))),
    "gravity_assist": lambda m, case: plain(adapter.gravity_assist(
        m, *(case[k] for k in ("body", "r", "v", "v_spacecraft", "coefficient")))),
    "match_cost": match_cost,
    "is_feasible": lambda m, case: [bool(x) for x in adapter.is_feasible(
        m, *(case[k] for k in ("dates", "forward_end", "backward_end", "tolerance", "percent")))],
}


def main(output):
    here = Path("tests/reference")
    helpers = json.loads((here / "helpers.json").read_text())
    out = {"trajectories": {}, "planet_table": [planet_table(case) for case in helpers["planet_table"]]}
    for name, evaluate in HELPERS.items():
        out[name] = [evaluate(adapter.build_mission(case["spec"]), case) for case in helpers[name]]
    for name, group in json.loads((here / "trajectories.json").read_text())["missions"].items():
        mission = adapter.build_mission(group["spec"])
        for member in group["members"]:
            out["trajectories"][member["id"]] = entry_for(mission, np.array(member["member"]))
            print(member["id"], out["trajectories"][member["id"]]["tight"]["cost"], flush=True)
    Path(output).write_text(json.dumps(out))


if __name__ == "__main__":
    main(sys.argv[1])
