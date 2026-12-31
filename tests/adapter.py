"""The only test file that imports the project.

Every test calls the project through this module. When code moves, is renamed
or changes signature, update this file and leave the tests alone.

The dictionaries below (``bod``, ``opts``, ``var``, ``const``) are the project's
own. Tests build them from a neutral "mission spec" (plain JSON types, see
``build_mission``), so a change to the project's option layout also stays here.
"""
from __future__ import annotations

import contextlib
import copy
import functools
import sys
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from julian import to_jd

import PI_MGALT_STOpS
import PI_MGALT_STOpS_Demo
from Algorithms.Algorithm_Parameters.parametersDE import parametersDE
from Algorithms.Algorithm_Parameters.parametersGA import parametersGA
from Algorithms.Algorithm_Parameters.parametersMBH import parametersMBH
from Algorithms.Algorithm_Parameters.parametersPSO import parametersPSO
from Algorithms.Differential_Evolution.MGALT_DE import MGALT_DE
from Algorithms.Genetic_Algorithm.MGALT_GA import MGALT_GA
from Algorithms.Genetic_Algorithm.MGALT_GA_mating import MGALT_GA_mating
from Algorithms.Monotonic_Basin.MGALT_MBH import MGALT_MBH
from Algorithms.Monotonic_Basin.MGALT_MBH_basin import MGALT_MBH_basin
from Algorithms.Monotonic_Basin.MGALT_MBH_isFeasible import MGALT_MBH_isFeasible
from Algorithms.Monotonic_Basin.MGALT_MBH_randomize import MGALT_MBH_randomize
from Algorithms.Particle_Swarm.MGALT_PSO import MGALT_PSO
from Errors.errorMain import errorMain
from Island_Model.ISL_bestSoFarCheck import ISL_bestSoFarCheck
from Island_Model.ISL_modReplacement import ISL_modReplacement
from Island_Model.ISL_modSelection import ISL_modSelection
from Options.optionsCost import optionsCost
from Options.optionsIsland import optionsIsland
from Options.optionsLowThrust import optionsLowThrust
from Other_Functions.clusterPruning import clusterPruning
from Other_Functions.genPopn import genPopn
from Other_Functions.getConstants import getConstants
from Other_Functions.MGALT_bestLegs import MGALT_bestLegs
from Other_Functions.MGALT_fixToF import MGALT_fixToF
from Other_Functions.MGALT_stateBodies import MGALT_stateBodies
from Other_Functions.MGALT_varLimits import MGALT_varLimits
from Other_Functions.planetBodies import planetBodies
from Solvers.Cost_Functions.MGALT_FBSM_costFun import MGALT_FBSM_costFun
from Solvers.Direct import MGALT_DIR_FBSM_2D as _direct_module
from Solvers.Direct.MGALT_DIR_FBSM_2D_EOM import MGALT_DIR_FBSM_2D_EOM
from Solvers.Indirect import MGALT_IN_FBSM_2D as _indirect_module
from Solvers.Indirect.MGALT_IN_FBSM_2D_EOM import MGALT_IN_FBSM_2D_EOM
from Solvers.Transfer_Conditions.MGALT_conditionsGravityAssist import MGALT_conditionsGravityAssist
from Solvers.Transfer_Conditions.MGALT_conditionsInit import MGALT_conditionsInit
from Solvers.Transfer_Conditions.MGALT_conditionsTransFBSM import MGALT_conditionsTransFBSM
from Solvers.Transfer_Conditions.MGALT_convertHelioLVLH import MGALT_convertHelioLVLH

REPO_ROOT = Path(__file__).resolve().parents[1]

INDIRECT = "MGALT_IN_FBSM_2D"
DIRECT = "MGALT_DIR_FBSM_2D"
_SOLVER_MODULES = {INDIRECT: _indirect_module, DIRECT: _direct_module}

# Cost the indirect solver gives a member whose integration fails.
FAILED_INDIRECT_COST = 9999999999999999

# Which set of values in tests/reference/trajectories.json the code must match.
# "baseline" is the code before refactoring. "orbit3d_fixed" is the same baseline
# commit with only the orbit3D z-coordinate bug corrected (see reference/README.md).
# Change this in the commit that fixes that bug, not for any other reason.
REFERENCE_VARIANT = "baseline"


# --------------------------------------------------------------------------- #
# Making the project testable
# --------------------------------------------------------------------------- #

def project_modules():
    """Loaded modules whose source lies in the repo, without tests and venv."""
    return _project_modules(len(sys.modules))


@functools.lru_cache(maxsize=1)
def _project_modules(_count):       # looks again only when something was imported
    found = []
    for module in list(sys.modules.values()):
        source = getattr(module, "__file__", None)
        if not source:
            continue
        path = Path(source).resolve()
        if REPO_ROOT not in path.parents:
            continue
        first = path.relative_to(REPO_ROOT).parts[0]
        if first != "tests" and not first.startswith("."):
            found.append(module)
    return found


class _TimeWithoutSleep:
    """Stands in for the ``time`` module and records sleeps instead of waiting."""

    def __init__(self, real, naps):
        self._real, self._naps = real, naps

    def sleep(self, seconds):
        self._naps.append(seconds)

    def __getattr__(self, name):
        return getattr(self._real, name)


def make_testable(monkeypatch):
    """Remove the IPython requirement and the 10-15 s pauses.

    Only names inside project modules are replaced, because joblib needs the real
    ``time.sleep``. Returns the list that collects the skipped sleeps.
    """
    naps = []
    shell = SimpleNamespace(magic=lambda *a: None, run_line_magic=lambda *a: None)
    for module in project_modules():
        if hasattr(module, "get_ipython"):
            monkeypatch.setattr(module, "get_ipython", lambda: shell)
        timer = getattr(module, "time", None)
        if hasattr(timer, "sleep"):
            monkeypatch.setattr(module, "time", _TimeWithoutSleep(timer, naps))
    return naps


# --------------------------------------------------------------------------- #
# Missions
# --------------------------------------------------------------------------- #

@dataclass
class Mission:
    spec: dict
    bod: dict
    opts: dict
    var: dict
    const: dict

    @property
    def legs(self):
        return self.var["transfers"]

    @property
    def low(self):
        return np.array(self.var["low"], dtype=float)

    @property
    def high(self):
        return np.array(self.var["high"], dtype=float)

    @property
    def stride(self):
        """Number of genes from one departure date to the next."""
        if self.opts["solver"] == INDIRECT:
            return 11
        return 2 * self.opts["thrust"]["Nseg"] + 5

    def departure_index(self, leg):
        return leg * self.stride

    def tof_index(self, leg):
        return self.legs * self.stride - 4 if leg == self.legs - 1 else (leg + 1) * self.stride - 1

    def control_indices(self, flyby):
        """Genes of the two velocity-change controls of flyby 0, 1, ..."""
        end = (flyby + 1) * self.stride
        return [end - 3, end - 2]


def thrust_options(name, tof, margin):
    return optionsLowThrust({"tof_total": tof, "tof_margin": margin}, name)


def cost_options(solver):
    cost, weighting, _ = optionsCost({"solver": solver}, "default")
    return cost, weighting


def island_options(name):
    return optionsIsland(name)


def algorithm_presets():
    return {
        "GA": {n: parametersGA(n) for n in ("75_30", "100_30", "300_115", "350_75", "450_180")},
        "DE": {n: parametersDE(n) for n in ("75_30", "100_30", "300_115", "350_75", "450_180")},
        "PSO": {n: parametersPSO(n) for n in ("50_50", "50_75", "250_100", "350_100", "350_150")},
        "MBH": {n: parametersMBH(n) for n in ("15000_1500", "1450_75", "2000_350", "750_300", "10000_800")},
    }


def _bod_and_opts(spec):
    bod = {
        "bodies": tuple(spec["bodies"]),
        "window1": datetime.fromisoformat(spec["window1"]),
        "window2": datetime.fromisoformat(spec["window2"]),
    }
    opts = {
        "solver": spec["solver"],
        "tof_total": list(spec["tof"]),
        "tof_margin": [tuple(m) for m in spec["margin"]],
        "ephemeris": "JPL_Horizons",
        "constraint_Pruning": spec.get("constraint_pruning", "n"),
        "cluster_Pruning": "n",
        "best_Leg_Tracking": "y" if len(bod["bodies"]) > 2 else "n",
        "parallel": "n",
        "cost": dict(spec["cost"]),
        "weighting": dict(spec["weighting"]),
        "ode": {},
    }
    thrust = dict(spec["thrust"])
    if isinstance(thrust["thrust"], list):
        thrust["thrust"] = tuple(thrust["thrust"])
    thrust["tt_end"] = opts["tof_total"]
    thrust["time"] = opts["tof_margin"]
    opts["thrust"] = thrust
    return bod, opts


def time_span(spec):
    start = to_jd(datetime.fromisoformat(spec["window1"]))
    end = to_jd(datetime.fromisoformat(spec["window2"])) + sum(spec["tof"])
    return [start, end + sum(m[1] for m in spec["margin"])]


def planet_table(bodies, tspan):
    """Ephemeris samples: (positions, velocities, julian dates)."""
    bod = {"bodies": tuple(bodies), "tspan": list(tspan)}
    r, v, jd = planetBodies(bod, {"ephemeris": "JPL_Horizons"})
    return np.array(r), np.array(v), np.array(jd)


def make_spec(bodies, window1, window2, tof, margin, solver, thrust, pruning="n", **thrust_changes):
    """Mission spec in plain JSON types, with every option written out."""
    options = thrust_options(thrust, tof, margin)
    for derived in ("tt_end", "time"):
        options.pop(derived)
    options.update(thrust_changes)
    if isinstance(options["thrust"], tuple):
        options["thrust"] = list(options["thrust"])
    cost, weighting = cost_options(solver)
    return {
        "bodies": list(bodies), "window1": window1, "window2": window2,
        "tof": list(tof), "margin": [list(m) for m in margin],
        "solver": solver, "constraint_pruning": pruning,
        "thrust": options, "cost": cost, "weighting": weighting,
    }


def build_mission(spec):
    bod, opts = _bod_and_opts(spec)
    bod["tspan"] = time_span(spec)
    bod["bodies_R"], bod["bodies_V"], bod["bodies_JD"] = planetBodies(bod, opts)
    return Mission(spec, bod, opts, MGALT_varLimits(bod, opts), getConstants(bod))


def island_settings(islands, migrations, share, connections=None):
    n = len(islands)
    return {
        "Nmig": migrations, "Nisl": n, "isl_list": list(islands),
        "isl_conn": connections or tuple((1,) * n for _ in range(n)),     # (giver, receiver)
        "rep_pol": ["best_n"] * n, "rep_opt": [share] * n,
        "sel_pol": ["natural_selection"] * n, "sel_opt": [share] * n,
    }


_MISSING = object()


def change_input(mission, name, value=_MISSING):
    """Set one user input, e.g. 'window1' or 'MBH.per_feas'. Without a value, remove it."""
    *path, last = name.split(".")
    where = mission.bod if last in ("bodies", "window1", "window2") else mission.opts
    for key in path:
        where = where[key]
    if value is _MISSING:
        del where[last]
    else:
        where[last] = value


def ephemeris_dates(mission):
    """Julian dates of the first and last planet sample."""
    return mission.bod["bodies_JD"][0], mission.bod["bodies_JD"][-1]


def set_pruned_limits(mission, gene, low, high):
    mission.var["lowC"][gene], mission.var["highC"][gene] = low, high


def set_algorithms(mission, *, parallel=False, leg_tracking=None, islands=("GA", "DE", "PSO", "MBH"),
                   migrations=1, share=3, connections=None, **changes):
    """Copy of the mission with tiny algorithm settings. ``changes`` e.g. GA={'Npop': 6}."""
    mission = copy.deepcopy(mission)
    opts = mission.opts
    opts["parallel"] = "y" if parallel else "n"
    if leg_tracking is not None:
        opts["best_Leg_Tracking"] = "y" if leg_tracking else "n"
    opts["island"] = island_settings(islands, migrations, share, connections)
    opts["GA"] = {**parametersGA("75_30"), "Npop": 6, "Ngen": 3, "T": 2}
    opts["DE"] = {**parametersDE("75_30"), "Npop": 6, "Ngen": 3}
    opts["PSO"] = {**parametersPSO("50_50"), "Npop": 6, "tspan": 3, "K": 3}
    opts["MBH"] = {**parametersMBH("1450_75"), "N1_Outer": 5, "N1_Inner": 2, "N2_Outer": 2, "N2_Inner": 2,
                   "maxclst": 2, "per_feas": [75.0] * (migrations + 1), "per_rand": [0.1] * (migrations + 1)}
    for name, values in changes.items():
        opts[name].update(values)
    return mission


# --------------------------------------------------------------------------- #
# Solvers
# --------------------------------------------------------------------------- #

@dataclass
class Trajectory:
    """States are [radius DU, angle deg, radial vel, tangential vel DU/TU, mass kg]."""
    cost: float
    leg_costs: np.ndarray
    forward_start: np.ndarray = None    # (legs, 5) at the departure body
    forward_end: np.ndarray = None      # (legs, 5) at the match point
    backward_start: np.ndarray = None   # (legs, 5) at the arrival body
    backward_end: np.ndarray = None     # (legs, 5) at the match point
    dates: np.ndarray = None            # (legs, 2) departure and arrival, julian date
    member: np.ndarray = None           # member after the solver limited its controls


def raw_solver_result(mission, member):
    """What the solver returns, untouched."""
    solve = getattr(_SOLVER_MODULES[mission.opts["solver"]], mission.opts["solver"])
    return solve(np.array(member, dtype=float), mission.bod, mission.const, mission.opts, mission.var)


def evaluate(mission, member):
    member = np.array(member, dtype=float)
    solve = getattr(_SOLVER_MODULES[mission.opts["solver"]], mission.opts["solver"])
    cost, plot, legs = solve(member, mission.bod, mission.const, mission.opts, mission.var)
    out = Trajectory(float(np.ravel(cost)[0]), np.array(legs, dtype=float).ravel(), member=member)
    if "JD" not in plot:
        return out
    width = 9 if mission.opts["solver"] == INDIRECT else 6

    def states(name, row):
        table = np.asarray(plot[name], dtype=float)[row].reshape(mission.legs, width)
        return table[:, -5:].copy()

    out.forward_start, out.forward_end = states("transfers_fs", 0), states("transfers_fs", -1)
    out.backward_start, out.backward_end = states("transfers_bs", 0), states("transfers_bs", -1)
    out.dates = np.array(plot["JD"], dtype=float).reshape(mission.legs, 2)
    return out


def sun_mu_km(mission):
    """Gravitational parameter of the Sun in km^3/s^2."""
    return mission.const["Sun_mu"][0]


def sun_mu(mission):
    """Gravitational parameter of the Sun in DU^3/TU^2."""
    const = mission.const
    return const["Sun_mu"][0] * (const["TU"][0] * 86400) ** 2 / const["AU"][0] ** 3


def state_derivative(mission, state, thrust=None, angle=None):
    """Right-hand side of the equations of motion.

    Indirect state: 3 costates + 5 trajectory states. Direct state: 5 trajectory
    states, with the segment's thrust [N] and thrust angle [deg].
    """
    if mission.opts["solver"] == INDIRECT:
        rate = MGALT_IN_FBSM_2D_EOM(0.0, np.array(state), mission.const, mission.opts, sun_mu(mission))
    else:
        rate = MGALT_DIR_FBSM_2D_EOM(np.array(state), 0.0, mission.const, mission.opts, sun_mu(mission), thrust, angle)
    return np.array(rate, dtype=float)


@contextlib.contextmanager
def count_evaluations(mission):
    """Counts real solver calls. Works for serial runs only."""
    module, name = _SOLVER_MODULES[mission.opts["solver"]], mission.opts["solver"]
    original, calls = getattr(module, name), []

    def counted(*args):
        calls.append(1)
        return original(*args)

    setattr(module, name, counted)
    try:
        yield calls
    finally:
        setattr(module, name, original)


# --------------------------------------------------------------------------- #
# Deterministic helpers
# --------------------------------------------------------------------------- #

def variable_limits(mission):
    var = mission.var
    return {k: np.ravel(np.array(var[k], dtype=float)) for k in ("low", "high", "bin")}


def constants_for(bodies):
    """{name: number} without the units."""
    return {k: float(v[0]) for k, v in getConstants({"bodies": tuple(bodies)}).items()}


def body_state(mission, jd, body):
    rows = [3 * body, 3 * body + 1, 3 * body + 2]
    r, v = MGALT_stateBodies(np.float64(jd), mission.bod, mission.const, mission.opts, mission.var, rows)
    return np.array(r), np.array(v)


def initial_conditions(mission, jd, body):
    rows = [3 * body, 3 * body + 1, 3 * body + 2]
    r, v, *polar = MGALT_conditionsInit(np.float64(jd), mission.bod, mission.const, mission.opts, mission.var, rows)
    return {"r": np.array(r), "v": np.array(v), "polar": np.array(polar, dtype=float)}


def flyby_arrival_conditions(mission, jd, body, tof_days, mass, control):
    """State at arrival at a flyby body, with the velocity change of ``control``."""
    rows = [3 * body, 3 * body + 1, 3 * body + 2]
    tspan = [0.0, tof_days / mission.const["TU"][0]]
    out = MGALT_conditionsTransFBSM(np.float64(jd), mission.bod, mission.const, mission.opts, mission.var, tspan, mass, [1, 1],
                                    list(control) + [mission.opts["weighting"]["control_v"]], 1.0, rows)
    r, v, rad, ang, v_rad, v_tan, control, v_sc = out
    return {"r": np.array(r), "v": np.array(v), "polar": np.array([rad, ang, v_rad, v_tan], dtype=float),
            "control": np.array(control[:2], dtype=float), "v_spacecraft": np.array(v_sc)}


def gravity_assist(mission, body, r, v, v_spacecraft, coefficient):
    v_out, periapsis = MGALT_conditionsGravityAssist(
        mission.bod, mission.const, np.array(r), np.array(v), np.array(v_spacecraft), coefficient, body)
    return {"v_out": np.array(v_out), "periapsis": np.array([periapsis], dtype=float)}


def helio_to_lvlh(mission, r, v):
    r_l, v_l, rotation = MGALT_convertHelioLVLH(mission.const, np.array(r), np.array(v))
    return {"r": np.array(r_l), "v": np.array(v_l), "rotation": np.array(rotation)}


def match_cost(mission, radius, angle, v_rad, v_tan, time):
    """Cost of (legs, 2) forward/backward match-point values: total and per leg."""
    values = [np.array(a, dtype=float) for a in (radius, angle, v_rad, v_tan, time)]
    if mission.legs == 1:
        values = [a.ravel() for a in values]
    total, legs = MGALT_FBSM_costFun(0, *values, mission.const, mission.opts, mission.var)
    return float(np.ravel(total)[0]), np.array(legs, dtype=float).ravel()


def is_feasible(mission, dates, forward_end, backward_end, tolerance, percent):
    """Per-leg feasibility of match-point states and dates."""
    lead = np.zeros((mission.legs, 9 - 5 if mission.opts["solver"] == INDIRECT else 6 - 5))
    plot = {
        "JD": np.array(dates, dtype=float),
        "transfers_fs": np.hstack((lead, np.array(forward_end, dtype=float))).reshape(1, -1),
        "transfers_bs": np.hstack((lead, np.array(backward_end, dtype=float))).reshape(1, -1),
    }
    feasible = MGALT_MBH_isFeasible(mission.bod, mission.const, mission.opts, {"feas_tol": tolerance},
                                    mission.var, plot, percent)[0]
    return [bool(x) for x in feasible]


def fix_dates(mission, member):
    member = np.array(member, dtype=float)
    return np.ravel(MGALT_fixToF(mission.bod, mission.opts, mission.var, member))


# --------------------------------------------------------------------------- #
# Algorithms and island model
# --------------------------------------------------------------------------- #

@dataclass
class IslandResult:
    costs: np.ndarray           # best costs, sorted
    members: np.ndarray         # the members with those costs
    evaluations: int            # as reported
    min_cost: np.ndarray        # best cost of each generation
    all_costs: np.ndarray       # every cost the island reported
    all_leg_costs: np.ndarray
    selected: list = field(repr=False, default=None)
    mission: Mission = field(repr=False, default=None)


_ISLANDS = {"GA": MGALT_GA, "DE": MGALT_DE, "PSO": MGALT_PSO, "MBH": MGALT_MBH}


def empty_selection(mission):
    return empty_shared_list(mission.opts["island"])


def empty_shared_list(island):
    return [[{"f": [], "sol": []} for _ in island["isl_list"]] for _ in range(island["Nmig"] + 1)]


def run_island(mission, name, selected=None, migration=0):
    """Run one island once. ``mission`` keeps the best-leg memory between calls."""
    selected = empty_selection(mission) if selected is None else selected
    index = mission.opts["island"]["isl_list"].index(name)
    out = _ISLANDS[name](mission.bod, mission.const, mission.opts, mission.var, selected, migration, index, 0)
    info, selected, all_f, all_legs = out[0], out[1], out[2], out[-1]
    return IslandResult(np.ravel(info["f_best"]), np.array(info["optimal_soln"]), int(info["total_evals"]),
                        np.ravel(np.array(info["mincost"], dtype=float)), np.ravel(all_f), np.array(all_legs),
                        selected, mission)


def shared_solutions(selected, migration, island):
    cell = selected[migration][island]
    return np.ravel(cell["f"]), np.array(cell["sol"])


def best_leg_memory(mission):
    """[(members, per-leg costs)] remembered for each leg."""
    var = mission.var
    return [(var["bestLegMembers"][f"leg{i}"], var["bestLegCosts"][f"leg{i}"]) for i in range(mission.legs)]


def set_leg_substitution(mission, probability):
    """Chance that an algorithm swaps in a leg from the best-leg memory."""
    mission.var["ps"] = probability


def remember_best_legs(mission, members, leg_costs):
    mission.var = MGALT_bestLegs(mission.var, np.array(members), np.array(leg_costs))


def generate_population(mission, algorithm):
    """(population, starting points the algorithm evaluates)."""
    members, bees = genPopn(algorithm, mission.opts, mission.opts[algorithm], mission.var)
    if algorithm == "PSO":
        return members, np.array([bees[i]["pos"][0] for i in range(len(bees))])
    return members, members


def ga_children(mission, parent1, parent2):
    opts = mission.opts
    return MGALT_GA_mating(mission.bod, opts, opts["GA"], mission.var, np.array(parent1), np.array(parent2))


def mbh_perturb(mission, member, percent):
    return np.ravel(MGALT_MBH_randomize(mission.bod, mission.opts, mission.var, np.array(member), percent))


def mbh_basin(mission, member, loop=1):
    """Basin search from a member: (cost, member, leg costs, evaluations)."""
    start = evaluate(mission, member)
    cost, best, legs, count = MGALT_MBH_basin(
        mission.bod, mission.const, mission.opts, mission.opts["MBH"], mission.var,
        start.cost, start.member, start.leg_costs[None, :], 0, 0, loop)
    return float(np.ravel(cost)[0]), np.ravel(best), np.ravel(legs), count


def update_best(costs, members, best_costs, best_members):
    f, m, _ = ISL_bestSoFarCheck(np.array(costs, dtype=float), np.array(members, dtype=float),
                                 np.array(best_costs, dtype=float).reshape(-1, 1), np.array(best_members, dtype=float), 0)
    return np.ravel(f), m


def select_for_sharing(island_options_, costs, members, selected, island, migration):
    f = np.array(costs, dtype=float).reshape(-1, 1)
    return ISL_modSelection(f, np.array(members, dtype=float), selected, island, migration, island_options_)[0]


def receive_shared(island_options_, selected, migration, island, population):
    return ISL_modReplacement(island_options_, selected, migration, island, np.array(population, dtype=float))


def prune_clusters(mission, dates):
    """Cluster pruning as the DE island runs it. Returns (lower, upper) pruned limits."""
    opts = {**mission.opts, "cluster_Pruning": "y"}
    index = ([0] + [mission.tof_index(i) for i in range(mission.legs - 1)] + [-1]
             + [mission.departure_index(i) for i in range(1, mission.legs)])
    var = clusterPruning(np.array(dates, dtype=float), opts, copy.deepcopy(mission.var), "DE", 1, index, 0)
    columns = index[: mission.legs + 1]
    return np.array(var["lowC"])[columns], np.array(var["highC"])[columns]


# --------------------------------------------------------------------------- #
# Input checks and complete runs
# --------------------------------------------------------------------------- #

def check_inputs(mission):
    """Run the project's input validation. Returns the settings that it may change."""
    opts = errorMain(mission.bod, mission.opts)[1]
    return {"leg_tracking": opts["best_Leg_Tracking"] == "y", "islands": list(opts["island"]["isl_list"]),
            "ephemeris": opts["ephemeris"]}


def all_inputs(mission):
    """Every option as text, to notice any change."""
    return repr(mission.opts)


def preset_names():
    skip = ("run",)
    return {
        "main": [n for n in vars(PI_MGALT_STOpS.presets) if not n.startswith("_") and n not in skip],
        "demo": [n for n in vars(PI_MGALT_STOpS_Demo.presets) if not n.startswith("_") and n not in skip],
    }


def preset_mission(program, name):
    """Inputs of a shipped mission, before the ephemeris is loaded."""
    module = {"main": PI_MGALT_STOpS, "demo": PI_MGALT_STOpS_Demo}[program]
    bod, opts = getattr(module.presets, name)()
    opts["ephemeris"] = "JPL_Horizons"
    return Mission({}, bod, opts, {}, {})


def run_program(program, mission, monkeypatch):
    """Run a whole optimization through the real entry point. Returns the best member."""
    module = {"main": PI_MGALT_STOpS, "demo": PI_MGALT_STOpS_Demo}[program]
    inputs = ("bodies", "window1", "window2")

    def preset():
        return {k: mission.bod[k] for k in inputs}, copy.deepcopy(mission.opts)

    monkeypatch.setattr(module.presets, "test_mission", staticmethod(preset), raising=False)
    return np.ravel(module.run("test_mission")[4])
