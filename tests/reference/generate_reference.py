"""How trajectories.json and helpers.json were made. The tests do not run this.

It ran once, on the code before any refactoring (solver code of commit 537bdaf):

    PYTHONPATH=.:tests python tests/reference/generate_reference.py

Do not run it again to make a failing test pass. It replaces functions inside the
modules of that commit, so it only works there. See README.md in this directory.
"""
import json
import platform
import subprocess
import warnings
from pathlib import Path

import adapter
import missions
import numpy as np
import Other_Functions.MGALT_stateBodies as state_module
import scipy
import Solvers.Direct.MGALT_DIR_FBSM_2D as direct_module
import Solvers.Indirect.MGALT_IN_FBSM_2D as indirect_module
from scipy.integrate import odeint, solve_ivp

warnings.filterwarnings("ignore")
HERE = Path(__file__).parent
LEGACY_ORBIT3D = state_module.orbit3D


# ---- The code's own integrators, or DOP853 at a far tighter tolerance -------- #

def _tight_solve_ivp(rtol, atol):
    def run(f, span, y0, t_eval=None, args=(), rtol_unused=None, **_):
        return solve_ivp(f, span, y0, t_eval=t_eval, args=args, method="DOP853", rtol=rtol, atol=atol)
    return run


def _tight_odeint(rtol, atol):
    def run(f, y0, t, args=(), **_):
        y0 = np.array([float(np.ravel(v)[0]) for v in y0]) if np.ndim(y0) else np.array([float(y0)])
        t = np.asarray(t, dtype=float)
        if len(t) == 1:
            return y0[None, :]
        scale = np.abs(y0).max() if len(y0) == 6 else 1.0    # planet states are in km
        out = solve_ivp(lambda s, y: np.atleast_1d(f(y, s, *args)), [t[0], t[-1]], y0, t_eval=[t[-1]],
                        method="DOP853", rtol=rtol, atol=atol * scale)
        rows = np.repeat(out.y.T[-1:], len(t), axis=0)       # only first and last rows are used
        rows[0] = y0
        return rows
    return run


def fixed_orbit3d(state, t, mu):
    """orbit3D with Rz = Y[2]. The project reads Y[3], which is Vx."""
    r3 = (state[0] ** 2 + state[1] ** 2 + state[2] ** 2) ** 1.5
    return [state[3], state[4], state[5], -mu * state[0] / r3, -mu * state[1] / r3, -mu * state[2] / r3]


def use(tolerance=None, fix_orbit3d=False):
    state_module.orbit3D = fixed_orbit3d if fix_orbit3d else LEGACY_ORBIT3D
    if tolerance is None:
        indirect_module.solve_ivp = solve_ivp
        direct_module.odeint = state_module.odeint = odeint
    else:
        indirect_module.solve_ivp = _tight_solve_ivp(*tolerance)
        direct_module.odeint = state_module.odeint = _tight_odeint(*tolerance)


TIGHT, TIGHTER = (1e-12, 1e-12), (3e-14, 1e-14)


# ---- Members ------------------------------------------------------------------ #

def round_dates(mission, x):
    """Put every departure, flyby and arrival on an ephemeris sample (0.25 day grid)."""
    x = x.copy()
    x[0] = np.round(x[0] * 4) / 4
    for leg in range(mission.legs):
        tof = mission.tof_index(leg)
        x[tof] = np.round(x[tof] * 4) / 4
        if leg:
            x[mission.departure_index(leg)] = x[mission.departure_index(leg - 1)] + x[mission.tof_index(leg - 1)]
    return x


def bug_free(mission, x):
    """Member whose cost does not depend on any solver bug known today (to about 4e-7 relative)."""
    x = round_dates(mission, x)
    if mission.spec["solver"] == adapter.INDIRECT:
        if mission.legs == 1:                       # arrival costates are read from genes 4, 3, 2
            x[5], x[6] = x[3], x[2]
        for leg in range(1, mission.legs - 1):      # middle legs read the costates of the outer legs
            x[11 * leg + 1: 11 * leg + 4] = x[-7:-4]
            x[11 * leg + 4: 11 * leg + 7] = x[4:7]
            # Their flyby velocity change uses the mass of the first leg, so make it tiny.
            # Exactly zero would crash MGALT_conditionsGravityAssist (acos of 1 + rounding).
            x[mission.control_indices(leg)] = [1e-5, -1e-5]
    return x


def known_bugs(mission, x):
    tags = []
    if not np.array_equal(x, round_dates(mission, x)):
        tags.append("orbit3d_z")
    if mission.spec["solver"] == adapter.INDIRECT and not np.array_equal(x, bug_free(mission, round_dates(mission, x))):
        base, clean = round_dates(mission, x), bug_free(mission, x)
        if not np.array_equal(base, clean):
            tags.append("indirect_single_costates" if mission.legs == 1 else "indirect_middle_legs")
    if mission.spec["thrust"]["thrust_method"] == "constant" and mission.spec["solver"] == adapter.DIRECT:
        last = x[-1 - 2 * mission.opts["thrust"]["Nseg"]: -1: 2][mission.opts["thrust"]["Nseg"] // 2:]
        if len(set(last)) > 1:
            tags.append("direct_last_leg_mass")
    return tags


def on_off_members(rng):
    direct = adapter.build_mission(missions.SPECS["direct_2"])
    out = []
    for kind in ("all_on", "switching"):
        x = round_dates(direct, direct.low + rng.random(len(direct.low)) * (direct.high - direct.low))
        thrust_genes = [i for leg in range(2) for i in range(leg * 65 + 1, leg * 65 + 61, 2)]
        x[thrust_genes] = 1.0 if kind == "all_on" else (rng.random(60) < 0.7).astype(float)
        out.append((kind, x))
    return out


def members_of(name, mission):
    rng = np.random.default_rng(537)
    if name == "direct_2_onoff":
        return on_off_members(rng)
    good = [np.array(m) for m in json.loads((HERE / "good_members.json").read_text())[name]]

    def random_member():
        x = mission.low + rng.random(len(mission.low)) * (mission.high - mission.low)
        for leg in range(1, mission.legs):
            x[mission.departure_index(leg)] = x[mission.departure_index(leg - 1)] + x[mission.tof_index(leg - 1)]
        return x

    out = [(f"good_{i}", x) for i, x in enumerate(good)]
    out += [(f"random_{i}", random_member()) for i in range(4)]
    out += [("clean_good", bug_free(mission, good[0]))]
    clean = [(f"clean_{i}", bug_free(mission, random_member())) for i in range(4 if name == "indirect_5" else 3)]
    if name == "indirect_5":
        del clean[2]    # its cost still moves by 5e-6 when the middle-leg bug is fixed
    return out + clean


# ---- Trajectories ------------------------------------------------------------- #

FIELDS = ("leg_costs", "forward_start", "forward_end", "backward_start", "backward_end")


def as_json(t):
    return {"cost": t.cost, **{k: getattr(t, k).tolist() for k in FIELDS}}


def trajectory_reference(mission, x):
    entry = {}
    for variant, fix in (("baseline", False), ("orbit3d_fixed", True)):
        use(None, fix)
        value = adapter.evaluate(mission, x)
        noise = adapter.evaluate(mission, x * (1 + 1e-15 * np.random.default_rng(0).choice([-1, 1], len(x))))
        use(TIGHT, fix)
        tight = adapter.evaluate(mission, x)
        use(TIGHTER, fix)
        tighter = adapter.evaluate(mission, x)
        entry[variant] = {
            "value": as_json(value), "tight": as_json(tighter),
            "cost_error": abs(value.cost / tighter.cost - 1),
            "tight_uncertainty": abs(tight.cost / tighter.cost - 1),
            "rounding_noise": abs(noise.cost / value.cost - 1),
        }
        entry["dates"], entry["member_after"] = value.dates.tolist(), value.member.tolist()
    use()
    return entry


def trajectories():
    out = {}
    for name, spec in missions.SPECS.items():
        mission = adapter.build_mission(spec)
        rows = []
        for kind, x in members_of(name, mission):
            entry = {"id": f"{name}-{kind}", "known_bugs": known_bugs(mission, x), "member": x.tolist()}
            entry.update(trajectory_reference(mission, x))
            b = entry["baseline"]
            print(f"{entry['id']:26s} {b['value']['cost']:.8e} err {b['cost_error']:.1e} tight+- {b['tight_uncertainty']:.0e}"
                  f" noise {b['rounding_noise']:.0e} fix {entry['orbit3d_fixed']['value']['cost'] / b['value']['cost'] - 1:+.0e}"
                  f" {entry['known_bugs']}", flush=True)
            rows.append(entry)
        out[name] = {"spec": spec, "members": rows}
    return out


# ---- Helpers ------------------------------------------------------------------ #

def plain(d):
    return {k: np.asarray(v).tolist() for k, v in d.items()}


def helpers():
    out = {}
    rng = np.random.default_rng(1)
    all_bodies = ["Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune", "Pluto"]
    out["constants"] = [{"bodies": all_bodies, "expected": adapter.constants_for(all_bodies)}]

    out["planet_table"] = []
    for bodies, span in ((all_bodies, [2459154.5, 2462355.5]), (["Earth", "Mars"], [2440587.5, 2441400.0]),
                         (["Earth"], [2459300.0, 2459400.0])):
        r, v, jd = adapter.planet_table(bodies, span)
        columns = sorted({0, 1, len(jd) - 1, *rng.integers(0, len(jd), 9).tolist()})
        out["planet_table"].append({"bodies": bodies, "tspan": span, "shape": list(r.shape), "columns": columns,
                                    "jd": jd[columns].tolist(), "r": r[:, columns].tolist(), "v": v[:, columns].tolist(),
                                    "r_sum": r.sum(axis=1).tolist(), "v_sum": v.sum(axis=1).tolist()})

    built = {n: adapter.build_mission(s) for n, s in missions.SPECS.items()}
    out["variable_limits"] = [{"spec": m.spec, "expected": plain(adapter.variable_limits(m))}
                              for n, m in built.items() if n != "direct_2_onoff"]

    demo = built["indirect_2"]
    out["body_state"] = []
    for body in (0, 1, 2):
        for jd in (2459500.25, 2459500.3, 2459500.37, 2459999.99, 2460700.1249):
            row = {"spec": demo.spec, "jd": jd, "body": body}
            for variant, fix in (("baseline", False), ("orbit3d_fixed", True)):
                use(None, fix)
                value = np.concatenate(adapter.body_state(demo, jd, body))
                use(TIGHTER, fix)
                row[variant] = {"value": value.tolist(), "tight": np.concatenate(adapter.body_state(demo, jd, body)).tolist()}
            use()
            out["body_state"].append(row)

    # Dates on ephemeris samples, so that these do not depend on planet propagation.
    out["initial_conditions"] = [
        {"spec": demo.spec, "jd": jd, "body": body, "expected": plain(adapter.initial_conditions(demo, jd, body))}
        for body in (0, 1, 2) for jd in (2459400.25, 2459800.0, 2460999.75)]
    out["flyby_arrival_conditions"], out["gravity_assist"], out["helio_to_lvlh"] = [], [], []
    for jd, control, mass, tof in ((2459900.5, [0.2, -0.3], 17000.0, 700.0), (2460100.25, [0.9, 0.8], 16000.0, 850.0),
                                   (2460100.25, [-0.95, 0.7], 15000.0, 652.5), (2460000.0, [0.0, 0.0], 18000.0, 750.0),
                                   (2459950.75, [-0.6, -0.99], 17500.0, 800.0)):
        arrival = adapter.flyby_arrival_conditions(demo, jd, 1, tof, mass, control)
        out["flyby_arrival_conditions"].append({"spec": demo.spec, "jd": jd, "body": 1, "tof_days": tof, "mass": mass,
                                                "control": control, "expected": plain(arrival)})
        for coefficient in (0.0, 0.37, 1.0):
            if control == [0.0, 0.0]:
                continue
            given = {"body": 1, "r": arrival["r"].tolist(), "v": arrival["v"].tolist(),
                     "v_spacecraft": arrival["v_spacecraft"].tolist(), "coefficient": coefficient}
            leave = adapter.gravity_assist(demo, **given)
            out["gravity_assist"].append({"spec": demo.spec, **given, "expected": plain(leave)})
        given = {"r": arrival["r"].tolist(), "v": arrival["v_spacecraft"].tolist()}
        out["helio_to_lvlh"].append({"spec": demo.spec, **given, "expected": plain(adapter.helio_to_lvlh(demo, **given))})

    out["match_cost"] = []
    for name in ("indirect_1", "indirect_2", "indirect_5"):
        for time_weight in (0, 1):
            spec = json.loads(json.dumps(missions.SPECS[name]))
            spec["cost"]["tt"] = time_weight
            m = adapter.build_mission(spec)
            args = {"radius": 1 + rng.random((m.legs, 2)), "angle": 360 * rng.random((m.legs, 2)),
                    "v_rad": rng.random((m.legs, 2)) - 0.5, "v_tan": rng.random((m.legs, 2)), "time": 10 * rng.random((m.legs, 2))}
            total, legs = adapter.match_cost(m, **args)
            out["match_cost"].append({"spec": spec, **plain(args), "expected": {"total": total, "legs": legs.tolist()}})

    out["state_derivative"] = []
    for state in ([0.3, -0.5, 0.2, 1.1, 40.0, 0.05, 0.95, 19000.0], [1.4, -2.0, 1.2, 2.3, 400.0, -0.2, 0.6, 16000.0],
                  [0.0, 0.7, -0.1, 5.1, -30.0, 0.3, 0.4, 14000.0], [-0.9, 0.0, 0.0, 0.8, 0.0, 0.0, 1.2, 20000.0]):
        out["state_derivative"].append({"spec": demo.spec, "state": state,
                                        "expected": adapter.state_derivative(demo, state).tolist()})
        for thrust, angle in ((0.0, 10.0), (1.37, 200.0), (2.26, -40.0)):
            m = built["direct_2"]
            out["state_derivative"].append({"spec": m.spec, "state": state[3:], "thrust": thrust, "angle": angle,
                                            "expected": adapter.state_derivative(m, state[3:], thrust, angle).tolist()})

    out["is_feasible"] = feasibility_cases(built)
    out["fix_dates"] = date_cases(built, rng)
    presets = adapter.algorithm_presets()
    for group in presets["MBH"].values():
        group.pop("feas_check")
    out["option_presets"] = json.loads(json.dumps({
        "algorithms": presets,
        "islands": {n: adapter.island_options(n) for n in ("2M-all", "3M-all", "4M-all", "5M-all")},
        "thrust": {n: adapter.thrust_options(n, [752, 1448], [[100, 100], [300, 300]])
                   for n in ("Custom-1", "Rauwolf", "Yam-STOUR", "Yam-GALLOP")},
        "cost": list(adapter.cost_options(adapter.INDIRECT)),
    }))
    return out


def feasibility_cases(built):
    cases = []
    for name in ("indirect_2", "direct_2"):
        m = built[name]
        dates = np.array([[m.low[0] + 10, m.low[0] + 10 + 850], [m.low[0] + 860, m.low[0] + 860 + 1350]])
        end = np.array([[1.4, 200.0, 0.1, 0.8, 18000.0], [3.5, 300.0, 0.2, 0.5, 16000.0]])
        changes = {"match": {}, "first leg radius": {(0, 0): 2e-3}, "second leg radial velocity": {(1, 2): 2e-3},
                   "second leg tangential velocity": {(1, 3): -2e-3}, "inside tolerance": {(0, 0): 9e-4, (1, 3): 9e-4},
                   "angle sign": {(0, 1): -400.0}, "angle ignored": {(1, 1): 40.0}, "both legs": {(0, 0): 1.0, (1, 0): 1.0}}
        for label, change in changes.items():
            other = end.copy()
            for where, delta in change.items():
                other[where] += delta
            cases.append((m, label, dates, end, other))
        for label, shift in (("departs early", [[-20, -20], [-20, -20]]), ("departs late", [[2000, 2000], [2000, 2000]]),
                             ("second leg too long", [[0, 0], [0, 900]]), ("first leg too short", [[0, -600], [0, 0]])):
            cases.append((m, label, dates + np.array(shift), end, end))
    out = []
    for m, label, dates, forward, backward in cases:
        given = {"dates": dates.tolist(), "forward_end": forward.tolist(), "backward_end": backward.tolist(),
                 "tolerance": 1e-5, "percent": 100.0}
        out.append({"spec": m.spec, "label": label, **given, "expected": adapter.is_feasible(m, **given)})
    return out


def date_cases(built, rng):
    out = []
    for name in ("indirect_1", "indirect_2", "indirect_5", "direct_2", "direct_5"):
        m = built[name]
        first, last = m.bod["bodies_JD"][0], m.bod["bodies_JD"][-1]
        for label, start in (("inside", m.low[0] + 20.0), ("before the ephemeris", first - 30.0), ("after the ephemeris", last - 100.0)):
            if m.legs == 1 and label == "after the ephemeris":
                continue        # known bug, see test_dates.py
            x = m.low + rng.random(len(m.low)) * (m.high - m.low)
            x[0] = start
            out.append({"spec": m.spec, "label": label, "member": x.tolist(), "expected": adapter.fix_dates(m, x).tolist()})
    return out


def write(name, data):
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
    data = {"provenance": {"commit": commit, "python": platform.python_version(), "numpy": np.__version__,
                           "scipy": scipy.__version__, "machine": platform.machine()}, **data}
    text = json.dumps(data, indent=1)
    # One line per list of numbers keeps the file readable.
    import re
    text = re.sub(r"\[\s+([^\[\]{}]*?)\s+\]", lambda g: "[" + re.sub(r"\s*\n\s*", " ", g.group(1)) + "]", text)
    (HERE / name).write_text(text + "\n")


if __name__ == "__main__":
    write("helpers.json", helpers())
    write("trajectories.json", {"missions": trajectories()})
