"""The only test file that imports the project.

Every test calls the project through this module. When code moves, is renamed
or changes signature, update this file and leave the tests alone.

Tests describe missions with a neutral "mission spec" (plain JSON types, see
``build_mission``) that uses the option names of the original code. The tables
below translate them, so a change to the project's options also stays here.
"""

from __future__ import annotations

import contextlib
import copy
import os
import shutil
from dataclasses import dataclass, field, replace
from datetime import datetime
from pathlib import Path

import numpy as np

from mgalt_stops import cli, plotting, propellant
from mgalt_stops import problem as problem_module
from mgalt_stops.config import Mission as Config
from mgalt_stops.ephemeris import download  # noqa: F401  (used by tests)
from mgalt_stops.ephemeris.constants import AU, BODIES, SUN_MU, SUN_RADIUS, TU_DAYS
from mgalt_stops.ephemeris.dates import from_jd, to_jd  # noqa: F401  (from_jd is used by tests)
from mgalt_stops.ephemeris.spk import sample_spk
from mgalt_stops.ephemeris.state import body_state as project_body_state
from mgalt_stops.ephemeris.tables import Ephemeris, load_ephemeris
from mgalt_stops.ephemeris.two_body import propagate
from mgalt_stops.flight import describe_flight
from mgalt_stops.islands import best_legs, de, ga, generative, lm, mbh, pso, surrogate
from mgalt_stops.islands.island import IslandResult as ProjectIslandResult
from mgalt_stops.islands.island import IslandRun
from mgalt_stops.islands.population import put_best_legs, random_members
from mgalt_stops.islands.pruning import find_clusters, prune_to_clusters  # noqa: F401  (one is used by tests)
from mgalt_stops.islands.random import roulette as roulette_wheel
from mgalt_stops.islands.repair import repair_dates, repair_member, repair_members
from mgalt_stops.islands.sharing import BestSolutions, choose_offer, empty_offers, receive_offers
from mgalt_stops.learning import encoding, legs, network, regression
from mgalt_stops.learning.experience import Experience
from mgalt_stops.learning.flow import Flow
from mgalt_stops.missions import MISSIONS, get_mission, load_mission  # noqa: F401  (one is used by tests)
from mgalt_stops.monitoring import LivePage, TerminalView, can_rewrite_lines, combine  # noqa: F401
from mgalt_stops.monitoring.tracker import Tracker, clock_time  # noqa: F401
from mgalt_stops.numerics.threads import map_as_finished
from mgalt_stops.optimizer import ALGORITHMS, RunResult, optimize
from mgalt_stops.options import (
    CostOptions,
    DEOptions,
    GAOptions,
    GenerativeOptions,
    IslandOptions,
    LMOptions,
    MBHOptions,
    PropellantOptions,
    PSOOptions,
    SurrogateOptions,
    ThrustOptions,
)
from mgalt_stops.plotting import history, plot_time_history, plot_trajectory
from mgalt_stops.presets import COST, DE, GA, ISLANDS, MBH, PSO, THRUST
from mgalt_stops.progress import Progress
from mgalt_stops.report import format_report
from mgalt_stops.report import speed_changes as project_speed_changes
from mgalt_stops.search_space import search_space
from mgalt_stops.solvers import conditions, encounter, engine, eom, flyby
from mgalt_stops.solvers.cost import match_cost as project_match_cost
from mgalt_stops.solvers.cost import scaled_gaps
from mgalt_stops.solvers.direct import fly_half
from mgalt_stops.solvers.evaluation import SOLVERS
from mgalt_stops.solvers.result import Evaluation
from mgalt_stops.solvers.setup import (  # noqa: F401  (some are only used by tests)
    DIRECT,
    INDIRECT,
    LT_DIRECT,
    LT_INDIRECT,
    MU,
    SEGMENTED,
    TU,
    force,
)

REPO_ROOT = Path(__file__).resolve().parents[1]

# Cost of a member whose integration fails.
FAILED_COST = 9999999999999999


def new_rng():
    """Generator that depends on numpy's global seed, which the tests set."""
    return np.random.default_rng(np.random.randint(2**31))


# --------------------------------------------------------------------------- #
# Option names of the specs -> names in the project
# --------------------------------------------------------------------------- #

_THRUST = {
    "Nseg": "segments",
    "orbits": "revolutions",
    "m0": "mass",
    "thrust_method": "method",
    "thrust": "thrust",
    "mdot_method": "mass_flow_method",
    "mdot": "mass_flow",
    "Isp": "isp",
    "n_available": "engines",
    "duty_cycle_type": "duty_cycle_method",
    "duty_cycle": "duty_cycle",
    "power": "power",
    "launch_dV_rad": "launch_dv_radial",
    "launch_dV_tan": "launch_dv_tangential",
}
_COST = {
    "tolR": "radius_tolerance",
    "tolTheta": "angle_tolerance",
    "tolU": "radial_velocity_tolerance",
    "tolV": "tangential_velocity_tolerance",
    "R": "radius_weight",
    "Theta": "angle_weight",
    "U": "radial_velocity_weight",
    "V": "tangential_velocity_weight",
    "tt": "time_weight",
}
_WEIGHTING = {"W_tof_conv": "time_tolerance", "control_v": "control_step"}
_SEARCHES = {"Npop": "searches", "Ngen": "steps"} | {
    name: name
    for name in (
        "candidates",
        "damping",
        "patience",
        "least_progress",
        "longest",
        "turn_rate",
        "hops",
        "hop_size",
        "good_enough",
    )
}
_ALGORITHMS = {
    "GA": (
        GAOptions,
        {
            "Npop": "population",
            "Ngen": "generations",
            "pc": "crossover_probability",
            "pm": "mutation_probability",
            "gen_method": "generation_method",
            "N_keep": "keep",
            "T": "tournament_size",
            "elite": "elite",
            "threshold": "threshold",
            "weight": "weight",
            "mate_method": "mating_method",
            "cross_points": "cross_points",
            "OB": "out_of_bounds",
        },
    ),
    "DE": (
        DEOptions,
        {
            "Npop": "population",
            "Ngen": "generations",
            "pc": "crossover_probability",
            "sel_method": "base_method",
            "F_method": "scale_method",
            "F": "scale",
            "surv_method": "survival_method",
            "T": "tournament_size",
            "weight": "weight",
        },
    ),
    "PSO": (
        PSOOptions,
        {
            "Npop": "population",
            "tspan": "steps",
            "vmax": "max_velocity",
            "K": "informants",
            "cl": "own_confidence",
            "cl_end": "final_own_confidence",
            "cmax": "others_confidence",
        },
    ),
    "MBH": (
        MBHOptions,
        {
            "N1_Outer": "global_members",
            "N1_Inner": "global_tries",
            "N2_Outer": "local_members",
            "N2_Inner": "local_tries",
            "maxclst": "max_clusters",
            "per_feas": "feasibility_percent",
            "per_rand": "perturbation_percent",
            "feas_tol": "feasibility_tolerance",
        },
    ),
    "LM": (LMOptions, _SEARCHES),
    "SURROGATE": (
        SurrogateOptions,
        {
            **_SEARCHES,
            "pool": "pool",
            "unguided": "unguided",
            "hidden": "hidden",
            "copies": "copies",
            "epochs": "epochs",
        },
    ),
    "GENERATIVE": (
        GenerativeOptions,
        {**_SEARCHES, "trained": "trained", "learned": "learned", "hidden": "hidden", "training": "training"},
    ),
}
_MISSION = {
    "bodies": "bodies",
    "window1": "window_start",
    "window2": "window_end",
    "margin": "time_margins",
    "solver": "solver",
    "ephemeris": "ephemeris",
    "ephemeris_file": "ephemeris_file",
    "constraint_Pruning": "constraint_pruning",
    "cluster_Pruning": "cluster_pruning",
    "best_Leg_Tracking": "best_leg_tracking",
}


def _to_spec(options, names):
    return {old: getattr(options, new) for old, new in names.items()}


def _from_spec(values, names):
    return {names[old]: value for old, value in values.items() if old in names}


def _switch(value):
    return {"y": True, "n": False}.get(value, value) if isinstance(value, str) else value


# --------------------------------------------------------------------------- #
# Missions
# --------------------------------------------------------------------------- #


@dataclass
class Mission:
    spec: dict
    config: Config
    problem: problem_module.Problem | None = None

    @property
    def legs(self):
        return self.config.legs

    @property
    def low(self):
        return self.problem.space.low.copy()

    @property
    def high(self):
        return self.problem.space.high.copy()

    @property
    def stride(self):
        """Number of genes from one departure date to the next."""
        if self.config.solver in SEGMENTED:
            stride = 2 * self.config.thrust.segments + 5
        else:
            stride = 8 if self.config.solver == LT_INDIRECT else 11
        return stride + self.config.both_flyby_sides

    def departure_index(self, leg):
        return leg * self.stride

    def tof_index(self, leg):
        return len(self.low) - 1 if leg == self.legs - 1 else (leg + 1) * self.stride - 1

    def side_index(self, flyby):
        """Gene of the side of the planet, only with 'both_flyby_sides'."""
        return (flyby + 1) * self.stride - 5

    def control_indices(self, flyby):
        """Genes of the two velocity-change controls of flyby 0, 1, ..."""
        end = (flyby + 1) * self.stride
        return [end - 3, end - 2]


def thrust_options(name, tof, margin):
    options = THRUST[name]
    spec = _to_spec(options, _THRUST)
    if name == "Rauwolf":  # the original preset leaves these out
        del spec["launch_dV_rad"], spec["launch_dV_tan"]
    if options.method != "equation":
        del spec["power"]  # new option, it means nothing here
    return {**spec, "orbit_check": "on" if options.force_revolutions else "off", "tt_end": tof, "time": margin}


def cost_options(solver):
    options = COST[solver.split("_")[0]]
    return {**_to_spec(options, _COST), "dV": 1}, _to_spec(options, _WEIGHTING)  # dV was never used


def island_options(name):
    return _island_spec(ISLANDS[name])


def _island_spec(options):
    n = len(options.algorithms)
    return {
        "Nmig": options.migrations,
        "Nisl": n,
        "isl_list": options.algorithms,
        "isl_conn": options.connections,
        "rep_pol": [options.replacement_method] * n,
        "rep_opt": options.receive,
        "sel_pol": [options.selection_method] * n,
        "sel_opt": options.share,
    }


def algorithm_presets():
    """Presets with the names of the original options. One that the original does not have only shows if it is set."""
    return {
        name: {
            preset: {key: value for key, value in _to_spec(options, _ALGORITHMS[name][1]).items() if value is not None}
            for preset, options in presets.items()
        }
        for name, presets in (("GA", GA), ("DE", DE), ("PSO", PSO), ("MBH", MBH))
    }


def time_span(spec):
    start = to_jd(datetime.fromisoformat(spec["window1"]))
    end = to_jd(datetime.fromisoformat(spec["window2"])) + sum(spec["tof"])
    return [start, end + sum(m[1] for m in spec["margin"])]


def planet_table(bodies, tspan):
    """Ephemeris samples: (positions, velocities, julian dates)."""
    table = load_ephemeris(bodies, *tspan)
    return table.positions, table.velocities, table.jd


JPL_FILE = REPO_ROOT / "PlanetData" / "de432s.bsp"


def jpl_table(bodies, tspan):
    """Like ``planet_table``, from the ephemeris file of JPL."""
    table = sample_spk(JPL_FILE, bodies, *tspan)
    return table.positions, table.velocities, table.jd


def rebuild(mission):
    """Prepare the mission again after its inputs were changed."""
    mission.config.validate()
    mission.problem = problem_module.build_problem(mission.config)
    return mission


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
        "bodies": list(bodies),
        "window1": window1,
        "window2": window2,
        "tof": list(tof),
        "margin": [list(m) for m in margin],
        "solver": solver,
        "constraint_pruning": pruning,
        "thrust": options,
        "cost": cost,
        "weighting": weighting,
    }


def build_mission(spec):
    thrust = _from_spec(spec["thrust"], _THRUST)
    if isinstance(thrust["thrust"], list):
        thrust["thrust"] = tuple(thrust["thrust"])
    config = Config(
        bodies=tuple(spec["bodies"]),
        window_start=datetime.fromisoformat(spec["window1"]),
        window_end=datetime.fromisoformat(spec["window2"]),
        times_of_flight=list(spec["tof"]),
        time_margins=[tuple(m) for m in spec["margin"]],
        thrust=ThrustOptions(**thrust, force_revolutions=spec["thrust"]["orbit_check"] == "on"),
        islands=IslandOptions(0, ["GA"]),
        ga=GA["75_30"],
        solver=spec["solver"],
        cost=CostOptions(**_from_spec(spec["cost"], _COST), **_from_spec(spec["weighting"], _WEIGHTING)),
        both_flyby_sides=_switch(spec.get("both_flyby_sides", "n")),
        constraint_pruning=_switch(spec.get("constraint_pruning", "n")),
        cluster_pruning=False,
        best_leg_tracking=len(spec["bodies"]) > 2,
        parallel=False,
    )
    ephemeris = load_ephemeris(config.bodies, *config.date_span)
    space = search_space(config, ephemeris)
    return Mission(
        spec,
        config,
        problem_module.Problem(
            config, problem_module.solver_setup(config, ephemeris, space.layout), space, best_legs.BestLegs(config.legs)
        ),
    )


def octave_mission(inputs):
    """Mission with the inputs of a trajectory in reference/octave/results.json, which include the planet states."""
    options, member = inputs["OPT"], inputs["member"]
    thrust = options["thrust"]
    equations = {name: None for name in ("thrust", "mdot") if isinstance(thrust[name], str)}
    first, last = (from_jd(member[0] + days).date().isoformat() for days in (0, 1))
    mission = build_mission(
        {
            "bodies": inputs["BOD"]["bodies"],
            "window1": first,
            "window2": last,
            "tof": [thrust["tt_end"]],
            "margin": [[200, 200]],
            "solver": options["solver"],
            "thrust": {**thrust, **equations, "orbit_check": "off"},
            "cost": options["cost"],
            "weighting": options["weighting"],
        }
    )
    # By [date][body][axis] there, and (3 * bodies, dates) here
    positions, velocities = (np.asfortranarray(np.reshape(inputs["BOD"][name], (2, 6)).T) for name in ("R", "V"))
    planets = Ephemeris(np.array(inputs["BOD"]["JD"]), positions, velocities)
    mission.problem.setup = mission.problem.setup._replace(ephemeris=planets)
    return mission


def island_settings(islands, migrations, share, connections=None, **methods):
    """``methods``: receive (default: like share), selection_method, replacement_method."""
    options = {"share": share, "receive": share, "connections": connections, **methods}
    return IslandOptions(migrations, list(islands), **options)


def sharing_by_algorithm(mission):
    """Sharing options by the names of the islands, whatever their order."""
    options = mission.config.islands
    names = options.algorithms
    return {
        "share": dict(zip(names, options.share, strict=True)),
        "receive": dict(zip(names, options.receive, strict=True)),
        "connections": {
            (giver, receiver): options.connections[i][j]
            for i, giver in enumerate(names)
            for j, receiver in enumerate(names)
        },
    }


def change_sharing(mission, key, values):
    setattr(mission.config.islands, {"rep_opt": "receive", "sel_opt": "share"}[key], values)


def share_island_options(first, second):
    """Let both missions use the same options object."""
    second.config.islands = first.config.islands


def change_input(mission, name, value=None):
    """Set one user input, e.g. 'window1' or 'MBH.per_feas'. Without a value, remove it."""
    group, _, last = name.rpartition(".")
    if name in _ALGORITHMS:
        setattr(mission.config, name.lower(), value)
    elif not group:
        setattr(mission.config, _MISSION[name], _switch(value))
    elif name == "thrust.orbit_check":
        mission.config.thrust.force_revolutions = value == "on"
    elif group == "thrust":
        setattr(mission.config.thrust, _THRUST[last], value)
    else:
        setattr(getattr(mission.config, group.lower()), _ALGORITHMS[group][1][last], value)


def switches(mission):
    """Indices of the variables that are 0 or 1."""
    return np.flatnonzero(mission.problem.space.switches)


def ephemeris_dates(mission):
    """Julian dates of the first and last planet sample."""
    return mission.problem.setup.ephemeris.jd[[0, -1]]


def set_pruned_limits(mission, gene, low, high):
    mission.problem.space.pruned_low[gene], mission.problem.space.pruned_high[gene] = low, high


def set_algorithms(
    mission,
    *,
    parallel=False,
    leg_tracking=None,
    islands=("GA", "DE", "PSO", "MBH"),
    migrations=1,
    share=3,
    connections=None,
    sharing=None,
    **changes,
):
    """Copy of the mission with tiny algorithm settings. ``changes`` e.g. GA={'Npop': 6}."""
    mission = copy.deepcopy(mission)
    config = mission.config
    config.parallel = parallel
    if leg_tracking is not None:
        config.best_leg_tracking = leg_tracking
    config.islands = island_settings(islands, migrations, share, connections, **(sharing or {}))
    presets = algorithm_presets()
    tiny = {
        "GA": {**presets["GA"]["75_30"], "Npop": 6, "Ngen": 3, "T": 2},
        "DE": {**presets["DE"]["75_30"], "Npop": 6, "Ngen": 3},
        "PSO": {**presets["PSO"]["50_50"], "Npop": 6, "tspan": 3, "K": 3},
        "MBH": {
            **presets["MBH"]["1450_75"],
            "N1_Outer": 5,
            "N1_Inner": 2,
            "N2_Outer": 2,
            "N2_Inner": 2,
            "maxclst": 2,
            "per_feas": [75.0] * (migrations + 1),
            "per_rand": [0.1] * (migrations + 1),
        },
        "LM": {"Npop": 3, "Ngen": 3, "candidates": 2, "patience": 2},
        "SURROGATE": {"Npop": 3, "Ngen": 3, "candidates": 2, "patience": 2, "pool": 4, "hidden": (8,), "epochs": 2},
        "GENERATIVE": {"Npop": 3, "Ngen": 3, "candidates": 2, "patience": 2, "hidden": (8,), "training": 10},
    }
    for name, values in tiny.items():
        options, names = _ALGORITHMS[name]
        setattr(config, name.lower(), options(**_from_spec({**values, **changes.get(name, {})}, names)))
    learns = {"SURROGATE", "GENERATIVE"} & set(islands)
    mission.problem.experience = Experience(len(mission.low)) if learns else None
    return mission


# --------------------------------------------------------------------------- #
# Solvers
# --------------------------------------------------------------------------- #


@dataclass
class Trajectory:
    """States are [radius DU, angle deg, radial vel, tangential vel DU/TU, mass kg]."""

    cost: float
    leg_costs: np.ndarray
    forward_start: np.ndarray = None  # (legs, 5) at the departure body
    forward_end: np.ndarray = None  # (legs, 5) at the match point
    backward_start: np.ndarray = None  # (legs, 5) at the arrival body
    backward_end: np.ndarray = None  # (legs, 5) at the match point
    dates: np.ndarray = None  # (legs, 2) departure and arrival, julian date
    member: np.ndarray = None  # member after the solver limited its controls


def _evaluate_changed(mission, member):
    """Evaluation that takes note of inputs changed after the mission was built."""
    problem = mission.problem
    setup = problem_module.solver_setup(mission.config, problem.setup.ephemeris, problem.space.layout)
    return problem_module.evaluate_with_trajectory(replace(problem, mission=mission.config, setup=setup), member)


def raw_solver_result(mission, member):
    """What the solver returns, untouched: cost, trajectory and leg costs."""
    result = _evaluate_changed(mission, member)
    return result.cost, result.legs, result.leg_costs


def trajectory_points(mission, member):
    """States along the forward arc of the first leg, after three costates if the solver has them."""
    return _evaluate_changed(mission, np.array(member, dtype=float)).legs[0].forward.states


def fly_back(mission, member, end):
    """State at the match point of a direct solver, flown backward from any state at the arrival."""
    setup = mission.problem.setup
    half_time = member[-1] * 86400 / TU / 2
    return fly_half(setup, np.array(member, dtype=float), 0, False, np.array(end), -half_time)[1]


def result_of(mission, member):
    """A finished run without islands whose best member is ``member``."""
    return RunResult(mission.problem, _evaluate_changed(mission, np.array(member, dtype=float)), [], 0.0)


def drawn(axes, name):
    """Points (n, 2) of every line with that name in its ``gid``, one below the other, without the gaps."""
    points = np.vstack([line.get_xydata() for line in axes.lines if (line.get_gid() or "") == name])
    return points[np.isfinite(points).all(axis=1)]


def plotted_flight(mission, member):
    """Points of the spacecraft in the plot of the trajectory [DU], and its days since departure in that of the mass."""
    result = result_of(mission, member)
    view = plot_trajectory(result).axes[0]
    flight = np.vstack([drawn(view, f"leg 1 {part}") for part in ("thrust", "coast")])
    mass = next(axes for axes in plot_time_history(result).axes if axes.get_ylabel() == "Mass (kg)")
    return flight, drawn(mass, "leg 1")[:, 0] - (member[0] - 2440587.5)


def loosened_result(mission, member):
    """The same, with tolerances so large that every trajectory is closed."""
    problem = loosen_tolerances(mission, 1e9).problem
    return RunResult(problem, problem_module.evaluate_with_trajectory(problem, np.array(member, dtype=float)), [], 0.0)


def failed_result(result):
    """The same run, as if the best trajectory could not be integrated."""
    return replace(result, best=Evaluation(FAILED_COST, result.best.leg_costs, result.best.member))


def result_with_island(mission, members):
    """A finished run with one island that has found these members."""
    problem, members = mission.problem, np.array(members, dtype=float)
    results = [problem_module.evaluate_with_trajectory(problem, member) for member in members]
    costs, leg_costs = problem_module.costs_of(results)
    order = np.argsort(costs)
    record = np.array([[len(costs), min(costs)]])
    island = ProjectIslandResult(
        costs[order], members[order], len(costs), costs, costs, costs, leg_costs, convergence=record
    )
    return RunResult(problem, results[order[0]], [[island]], 0.0)


def flight_of(mission, member, points=400):
    """The best trajectory as the figures and the report get it."""
    result = result_of(mission, member)
    return describe_flight(result.problem, result.best, points)


def figure_of(result, name):
    return plotting.figures_of(result)[name](result)


def save_plots(result, folder, file_format="png"):
    return [file.name for file in plotting.save_plots(result, folder, file_format)]


def rows_of_labels(x, lengths):
    return history._rows(np.array(x, dtype=float), lengths)


def evaluate(mission, member):
    result = problem_module.evaluate(mission.problem, np.array(member, dtype=float))
    return Trajectory(
        float(result.cost),
        result.leg_costs,
        result.forward_start,
        result.forward_end,
        result.backward_start,
        result.backward_end,
        result.dates,
        result.member,
    )


@dataclass
class Arc:
    """A piece of a trajectory with constant controls: an arc of the indirect solver or a segment of the direct one."""

    points: np.ndarray  # (samples, 5 or 8) states at equal time steps
    duration: float  # [TU], negative for the backward half of a leg
    rates: object  # function: state -> derivative
    match: np.ndarray | None  # state at the match point from the evaluation, if the piece ends there


def arcs(mission, member):
    """All pieces of a trajectory with their points for plots."""
    result = problem_module.evaluate_with_trajectory(mission.problem, np.array(member, dtype=float))
    out = []
    for i, leg in enumerate(result.legs):
        for arc, match in zip(leg.arcs, (result.forward_end[i], result.backward_end[i]), strict=False):
            if mission.config.solver in SEGMENTED:
                options = mission.config.thrust
                newton = arc.thrust if options.method == "variable" else (arc.thrust != 0) * options.full_thrust
                controls = list(zip(newton, arc.angle, strict=True))
            else:
                controls = [()]
            for piece, control in enumerate(controls):
                size = len(arc.states) // len(controls)
                samples = slice(piece * size, (piece + 1) * size)
                times = arc.times[samples]
                out.append(
                    Arc(
                        arc.states[samples],
                        times[-1] - times[0],
                        lambda state, control=control: state_derivative(mission, state, *control),
                        match if piece == len(controls) - 1 else None,
                    )
                )
    return out


def evaluate_population(mission, members, workers):
    """Costs, leg costs and members after the evaluation of many members on some threads."""
    members = np.array(members, dtype=float)
    results = problem_module.solve(mission.config.solver, mission.problem.setup, members, workers)
    return np.array([r.cost for r in results]), np.array([r.leg_costs for r in results]), members


def solver_versions(mission):
    """Number of argument types that the solver of a mission has been compiled for."""
    return len(SOLVERS[mission.config.solver].signatures)


# For a separate process: one newton in the units of the solvers, from a small compiled function
# that uses constants of another file.
COMPILED_FORCE = "from mgalt_stops.solvers.setup import force; print(force(1.0))"


def copy_compiled_code(folder):
    """Copy the files that hold compiled code. Returns the file with the constants."""
    for part in ("__init__.py", "numerics", "solvers", "ephemeris"):
        source, target = REPO_ROOT / "src" / "mgalt_stops" / part, folder / "mgalt_stops" / part
        if source.is_file():
            target.parent.mkdir()
            shutil.copy(source, target)
        else:
            shutil.copytree(source, target, ignore=shutil.ignore_patterns("__pycache__", "data"))
    return folder / "mgalt_stops" / "ephemeris" / "constants.py"


def start_costates(mission, member):
    """Costates at the departure and the arrival of each leg, both (legs, 3)."""
    legs = problem_module.evaluate_with_trajectory(mission.problem, np.array(member, dtype=float)).legs
    return np.array([leg.forward.states[0, :3] for leg in legs]), np.array([leg.backward.states[0, :3] for leg in legs])


def sun_mu_km(mission):
    """Gravitational parameter of the Sun in km^3/s^2."""
    return SUN_MU


def sun_mu(mission):
    """Gravitational parameter of the Sun in DU^3/TU^2."""
    return MU


def state_derivative(mission, state, thrust=None, angle=None):
    """Right-hand side of the equations of motion.

    Indirect state: 3 costates + 5 trajectory states. Direct state: 5 trajectory
    states, with the segment's thrust [N] and thrust angle [deg].
    """
    options, solver = mission.config.thrust, mission.config.solver
    flow = options.full_mass_flow * TU
    solar = float(engine.solar_parts(mission.problem.setup))
    varying = (solar,) if solar else ()
    state = np.array(state, dtype=float)
    derivative = np.empty(len(state))
    if solver in SEGMENTED:
        if options.mass_flow_method == "equation":
            flow *= thrust / options.full_thrust
        angle = np.radians(angle)
        rates = eom.solar_direct_rates if solar else eom.direct_rates
        rates(
            state,
            (MU, force(float(thrust)), np.sin(angle), np.cos(angle), flow if thrust else 0.0, *varying),
            derivative,
        )
    elif solver == LT_INDIRECT:
        rates = eom.solar_free_costate_rates if solar else eom.free_costate_rates
        rates(state, (MU, force(options.full_thrust), flow, *varying), derivative)
    else:
        rates = eom.solar_indirect_rates if solar else eom.indirect_rates
        sides = tuple(eom.costate_side(costate) for costate in state[:3])
        rates(state, (MU, force(options.full_thrust), flow, sides, *varying), derivative)
    return derivative


def solar_power(radius):
    """Share of the power at 1 AU."""
    return engine.power_share(float(radius))


PEAK_RADIUS = engine.PEAK_RADIUS  # of the solar power [DU]


@contextlib.contextmanager
def count_evaluations(mission):
    """Counts the members that the solvers really get."""
    original, calls = problem_module.solve, []

    def counted(solver, setup, members, *workers):
        calls.extend([1] * len(members))
        return original(solver, setup, members, *workers)

    problem_module.solve = counted
    try:
        yield calls
    finally:
        problem_module.solve = original


# --------------------------------------------------------------------------- #
# Deterministic helpers
# --------------------------------------------------------------------------- #


def variable_limits(mission):
    return {"low": mission.low, "high": mission.high, "bin": mission.problem.space.switches}


def constants_for(bodies):
    """{name: number} with the names of the original code."""
    out = {"AU": AU, "TU": TU_DAYS, "Sun_rad": SUN_RADIUS, "Sun_mu": SUN_MU, "Sun_rp": SUN_RADIUS}
    for name in bodies:
        for label, value in zip(("rad", "mu", "rp", "SOI", "per"), BODIES[name], strict=True):
            out[f"{name}_{label}"] = value
    return {k: float(v) for k, v in out.items()}


def body_state(mission, jd, body):
    return project_body_state(mission.problem.setup.ephemeris, np.float64(jd), body)


def initial_conditions(mission, jd, body):
    r, v, polar = conditions.planet_conditions(mission.problem.setup, np.float64(jd), body)
    return {"r": r, "v": v, "polar": np.array(polar)}


def orbit_state(position, velocity, angle):
    """Polar state where the two-body orbit through a state [km, km/s] reaches an angle [deg]."""
    return np.array(conditions.orbit_state(np.array(position), np.array(velocity), float(angle)))


def polar_state(position, velocity):
    """Radius [DU], angle [deg], radial and tangential velocity [DU/TU]."""
    return np.array(conditions.polar_state(np.array(position), np.array(velocity)))


def two_body_motion(position, velocity, seconds):
    """State after a time of two-body motion around the Sun."""
    end = propagate(np.concatenate((position, velocity)), float(seconds))
    return end[:3], end[3:]


def flyby_arrival_conditions(mission, jd, body, tof_days, mass, control):
    """State at arrival at a flyby body, with the velocity change of ``control``."""
    r, v, polar, control, v_spacecraft = flyby.arrival_conditions(
        mission.problem.setup, np.float64(jd), body, tof_days / TU_DAYS, mass, 1.0, *map(float, control)
    )
    return {"r": r, "v": v, "polar": np.array(polar), "control": np.array(control), "v_spacecraft": v_spacecraft}


def gravity_assist(mission, body, r, v, v_spacecraft, coefficient, mu=None, clockwise=False):
    """Velocity after a flyby and its periapsis radius. ``mu`` replaces the gravity of the planet [km^3/s^2]."""
    setup = mission.problem.setup
    if mu is not None:
        setup = setup._replace(body_mu=np.full(len(setup.body_mu), float(mu)))
    v_out, periapsis = flyby.gravity_assist(
        setup, body, np.array(r), np.array(v), np.array(v_spacecraft), coefficient, clockwise
    )
    return {"v_out": v_out, "periapsis": np.array([periapsis])}


def helio_to_lvlh(mission, r, v):
    rotation, velocity = conditions.lvlh_frame(np.array(r), np.array(v))
    return {"r": rotation[:, 0], "v": velocity, "rotation": rotation}


def match_cost(mission, radius, angle, v_rad, v_tan, time):
    """Cost of (legs, 2) forward/backward match-point values: total and per leg."""
    states = np.stack([np.array(a, dtype=float) for a in (radius, angle, v_rad, v_tan)], axis=2)
    times = np.sum(np.array(time, dtype=float), axis=1)
    legs = np.array(
        [
            project_match_cost(mission.problem.setup, leg, forward, backward, flight_time)
            for leg, (forward, backward, flight_time) in enumerate(zip(states[:, 0], states[:, 1], times, strict=True))
        ]
    )
    return float(np.sum(legs)), legs


def cost_of_flight_time(mission, member, tolerance):
    """Leg costs if only the difference from the wanted time of flight counts."""
    setup = mission.problem.setup._replace(weights=np.zeros(4), time_weight=1.0, time_tolerance=float(tolerance))
    problem = replace(mission.problem, setup=setup)
    return problem_module.evaluate(problem, np.array(member, dtype=float)).leg_costs


def is_feasible(mission, dates, forward_end, backward_end, tolerance, percent):
    """Per-leg feasibility of match-point states and dates."""
    result = Evaluation(
        0.0,
        np.zeros(mission.legs),
        None,
        np.array(dates, dtype=float),
        np.array(forward_end, dtype=float),
        np.array(backward_end, dtype=float),
    )
    return [bool(x) for x in mbh.feasible_legs(mission.problem, result, tolerance * percent)]


def is_flight_feasible(mission, member, share):
    """Whether a flight passes the sphere of influence of its target, made larger by a share of its radius."""
    result = problem_module.evaluate(mission.problem, np.array(member, dtype=float))
    return bool(mbh.feasible_legs(mission.problem, result, share)[0])


def first_entry(path, center, radius):
    found, state = encounter.first_entry(np.array(path, dtype=float), *map(float, center), float(radius))
    return bool(found), state


def cartesian_path(states):
    """x, y, vx, vy of states that end with radius, angle, radial and tangential velocity, and mass."""
    return encounter.cartesian_path(np.ascontiguousarray(states[:, -5:]))


def fix_dates(mission, member):
    return repair_dates(mission.problem, np.array(member, dtype=float))


# --------------------------------------------------------------------------- #
# Algorithms and island model
# --------------------------------------------------------------------------- #


@dataclass
class IslandResult:
    costs: np.ndarray  # best costs, sorted
    members: np.ndarray  # the members with those costs
    evaluations: int  # as reported
    min_cost: np.ndarray  # best cost of each generation
    all_costs: np.ndarray  # every cost the island reported
    all_leg_costs: np.ndarray
    selected: list = field(repr=False, default=None)
    mission: Mission = field(repr=False, default=None)


def empty_selection(mission):
    return empty_shared_list(mission.config.islands)


def empty_shared_list(island):
    return empty_offers(_islands(island))


def _islands(island):
    """Options from island_settings as they are, or from the neutral names of island_options."""
    if isinstance(island, IslandOptions):
        return island
    return IslandOptions(island["Nmig"], island["isl_list"], island["sel_opt"], island["rep_opt"])


def run_island(mission, name, selected=None, migration=0):
    """Run one island once. ``mission`` keeps the best-leg memory between calls."""
    selected = empty_selection(mission) if selected is None else selected
    index = mission.config.islands.algorithms.index(name)
    out = ALGORITHMS[name](IslandRun(mission.problem, new_rng(), selected, migration, index, lambda progress: None))
    return IslandResult(
        out.costs, out.members, out.evaluations, out.best_costs, out.all_costs, out.all_leg_costs, selected, mission
    )


def shared_solutions(selected, migration, island):
    return selected[migration][island]


def best_leg_memory(mission):
    """[(members, per-leg costs)] remembered for each leg."""
    memory = mission.problem.best_legs
    return [(np.array(m), np.array(c)) for m, c in zip(memory.members, memory.leg_costs, strict=True)]


def set_best_leg_memory(mission, members):
    """Remember one member for each leg."""
    memory = mission.problem.best_legs
    memory.members = [[member] for member in members]
    memory.leg_costs = [[np.zeros(mission.legs)] for _ in members]


def set_leg_substitution(mission, probability):
    """Chance that an algorithm swaps in a leg from the best-leg memory."""
    mission.problem.best_legs.probability = probability


def remember_best_legs(mission, members, leg_costs):
    mission.problem.best_legs.remember(np.array(members), np.array(leg_costs))


SEARCHING = ("LM", "SURROGATE", "GENERATIVE")  # islands that follow the derivatives of the gaps


def generate_population(mission, algorithm):
    """Starting members, as the island makes them."""
    if algorithm == "PSO":
        return pso.Swarm(mission.problem, new_rng()).positions
    options = getattr(mission.config, algorithm.lower())
    if algorithm in SEARCHING:
        return lm.random_candidates(
            mission.problem, new_rng(), options.searches * options.candidates, options.turn_rate
        )
    count = options.global_members if algorithm == "MBH" else options.population
    return random_members(mission.problem, new_rng(), count)


def ga_children(mission, parent1, parent2):
    return ga.mate(mission.problem, new_rng(), np.array(parent1), np.array(parent2))


def ga_tournament(mission, ranked):
    """The members that may become parents, elite first, out of members sorted by cost."""
    return ga.tournament(mission.config.ga, new_rng(), np.array(ranked))


def ga_next_generation(mission, members, costs):
    return ga.next_generation(mission.problem, new_rng(), np.array(members), np.array(costs, dtype=float))


def ga_crossover(mission, parent1, parent2):
    """Crossover only, without mutation, limits and dates."""
    return ga.crossover(mission.config.ga, new_rng(), np.array(parent1, dtype=float), np.array(parent2, dtype=float))


def pso_confidences(mission):
    """Confidence of the bees in their own velocity in every move of a round that leads to an evaluation."""
    return [pso.own_confidence(mission.config.pso, step) for step in range(mission.config.pso.steps - 1)]


def pso_informants(mission, bee):
    options = mission.config.pso
    return pso._informants(new_rng(), bee, options.population, options.informants)


def pso_own_best_costs(mission, costs_by_step):
    """Best cost each bee remembers after steps with the given costs."""
    swarm = pso.Swarm(mission.problem, new_rng())
    for costs in costs_by_step:
        swarm.remember(np.array(costs))
    return swarm.own_best_costs


def pso_shared(mission, costs_by_step):
    """What the bees know after moving once for each step with the given costs.

    Returns the positions of every step, before the move, the positions the bees learned from their
    informants, and the costs that belong to them.
    """
    swarm, positions = pso.Swarm(mission.problem, new_rng()), []
    for costs in costs_by_step:
        positions.append(swarm.positions.copy())
        swarm.remember(np.array(costs, dtype=float))
        pso.move(mission.problem, new_rng(), swarm, mission.config.pso.own_confidence)
    return np.array(positions), swarm.known_best, swarm.known_best_costs


def de_base_vectors(count):
    """For each member, the index of the member its base vector starts from."""
    return de._base_indices(new_rng(), count)


def roulette(costs, count, weight):
    """Indices of members picked by a roulette wheel."""
    return roulette_wheel(new_rng(), costs, count, weight)


def ga_parents(mission, ranked, costs):
    """The members that may have children, out of members sorted by cost."""
    return ga.select_parents(mission.config.ga, new_rng(), np.array(ranked), np.array(costs, dtype=float))


def ga_blend(mission, parent1, parent2, ranges):
    return ga.blend(mission.config.ga, new_rng(), np.array(parent1), np.array(parent2), np.array(ranges))


def de_survivors(mission, costs):
    """Costs of the half that goes on."""
    costs = np.array(costs, dtype=float)
    return de.survivors(mission.config.de, new_rng(), costs[:, None], costs, costs[:, None])[1]


def de_trials(mission, members):
    """A trial member for every member. The first one has the lowest cost."""
    members = np.array(members)
    return de.trial_members(mission.problem, new_rng(), members, np.arange(len(members), dtype=float))


def pso_moved(mission):
    """Positions of a new swarm after one move."""
    swarm = pso.Swarm(mission.problem, new_rng())
    pso.move(mission.problem, new_rng(), swarm, mission.config.pso.own_confidence)
    return swarm.positions


def mbh_starting_members(mission):
    rng = new_rng()
    return put_best_legs(mission.problem, rng, random_members(mission.problem, rng, mission.config.mbh.global_members))


def mbh_perturb(mission, member, percent):
    return mbh.perturb(mission.problem, new_rng(), np.array(member), percent)


def mbh_basin(mission, member, loop=1):
    """Basin search from a member: (cost, member, leg costs, evaluations)."""
    start, options = evaluate(mission, member), mission.config.mbh
    return mbh.explore_basin(
        mission.problem,
        new_rng(),
        start.cost,
        start.member,
        start.leg_costs,
        options.global_tries if loop == 1 else options.local_tries,
        options.feasibility_tolerance * options.feasibility_percent[0],
        options.perturbation_percent[0] / loop,
    )


def lm_slopes(mission, members):
    """Derivatives of the gaps (members, gaps, variables) as the LM island measures them, the variables that it
    may change, and the number of evaluations."""
    searches = _lm_searches(mission)
    members, *_, ends = searches._evaluate(np.array(members, dtype=float))
    return *searches.probes.slopes(members, ends), searches.free, members


def _lm_searches(mission):
    index = mission.config.islands.algorithms.index("LM")
    run = IslandRun(mission.problem, new_rng(), empty_selection(mission), 0, index, lambda progress: None)
    return lm.Searches(run, mission.config.lm)


def costate_rates_on_a_circle(mission, costates):
    """How costates change on a circle at the distance of the first planet, and the angular speed there, per TU."""
    radius = np.linalg.norm(mission.problem.setup.ephemeris.positions[:3, 0]) / AU
    rates, constants = np.zeros((len(costates), 8)), (1.0, 0.0, 0.0, (0.0, 0.0, 0.0))
    for costate, rate in zip(costates, rates, strict=True):
        eom.indirect_rates(np.array([*costate, radius, 0, 0, radius**-0.5, 1]), constants, rate)
    return rates[:, :3], radius**-1.5


def lm_hops(mission, homes):
    return _lm_searches(mission)._hop(np.array(homes))


def lm_after_descents(mission, ends):
    """Let one search end its descents at the given members, one after the other.

    Returns, after each, where it goes on, and how many descents in a row have found nothing better.
    """
    searches, place, states = _lm_searches(mission), np.array([0]), []
    searches.home_costs[0], searches.failures[0] = np.inf, 0
    for end in ends:
        searches._start(place, np.array([end]))
        searches._go_on(place)
        states.append((searches.members[0].copy(), int(searches.failures[0])))
    return states


def gaps_of(mission, members):
    """Gaps at the match points in tolerances (members, 4 * legs)."""
    results = problem_module.solve(mission.config.solver, mission.problem.setup, np.array(members, dtype=float))
    ends = lm.match_ends(results, mission.legs)
    return scaled_gaps(mission.problem.setup, ends[:, :, 0] - ends[:, :, 1]).reshape(len(members), -1)


def lm_step(values, gaps, slopes, damping):
    """One step for one search: the change of the variables, and the predicted gain."""
    change, predicted = lm.bounded_step(*(np.array([a], dtype=float) for a in (values, gaps, slopes, damping)))
    return change[0], predicted[0]


def _surrogate_searches(mission, run):
    return surrogate._ChosenStarts(run, mission.config.surrogate)


def _generative_searches(mission, run):
    return generative._ProposedStarts(run, mission.config.generative)


def new_starts(mission, algorithm, count=1):
    """Candidates for the next searches of an island, (candidates * count, variables), as it is at its start."""
    if mission.problem.experience is None:
        mission.problem.experience = Experience(len(mission.low))
    run = IslandRun(mission.problem, new_rng(), empty_selection(mission), 0, 0, lambda progress: None)
    make = {"LM": lambda m, r: lm.Searches(r, m.config.lm)}
    make |= {"SURROGATE": _surrogate_searches, "GENERATIVE": _generative_searches}
    return make[algorithm](mission, run).candidates(count)


def add_experience(mission, starts, ends, costs):
    """Pretend that descents have ended like this."""
    mission.problem.experience.add(np.array(starts), np.array(ends), np.array(costs, dtype=float))


def experience(mission):
    """Starts, ends and costs of all descents so far."""
    return mission.problem.experience.descents()


def repaired(mission, members):
    """Every member repaired by the function for one, and all of them by the one for many."""
    return np.array([repair_member(mission.problem, x) for x in members]), repair_members(mission.problem, members)


rank_correlation = surrogate.rank_correlation


def update_best(costs, members, best_costs, best_members):
    best = BestSolutions(*np.shape(best_members), legs=1)
    best.costs, best.members = np.array(best_costs, dtype=float), np.array(best_members, dtype=float)
    best.update(np.array(costs, dtype=float), np.array(members, dtype=float), np.zeros((len(costs), 1)))
    return best.costs, best.members


def select_for_sharing(island, costs, members, selected, index, migration):
    order = np.argsort(costs)
    selected[migration][index] = choose_offer(
        _islands(island), new_rng(), index, np.array(costs, dtype=float)[order], np.array(members)[order]
    )
    return selected


def receive_shared(island, selected, migration, index, population):
    return receive_offers(_islands(island), new_rng(), selected, migration, index, np.array(population, dtype=float))


def prune_clusters(mission, dates):
    """Cluster pruning as the DE island runs it. Returns (lower, upper) pruned limits."""
    problem = copy.deepcopy(mission.problem)
    prune_to_clusters(problem, np.array(dates, dtype=float))
    columns = problem.space.layout.dates[: mission.legs + 1]
    return problem.space.pruned_low[columns], problem.space.pruned_high[columns]


# --------------------------------------------------------------------------- #
# Input checks and complete runs
# --------------------------------------------------------------------------- #


def check_inputs(mission):
    """Run the project's input validation. Returns the settings that it may change."""
    config = mission.config
    config.validate()
    return {
        "leg_tracking": config.best_leg_tracking,
        "islands": list(config.islands.algorithms),
        "ephemeris": config.ephemeris,
    }


def all_inputs(mission):
    """Every option as text, to notice any change."""
    return repr(mission.config)


def preset_names():
    demos = [name for name in MISSIONS if name.startswith("demo")]
    return {"main": [name for name in MISSIONS if name not in demos], "demo": demos}


def preset_mission(program, name):
    """Inputs of a shipped mission, before the ephemeris is loaded."""
    return Mission({}, get_mission(name))


def report_of(mission, member):
    """The report as if ``member`` was the best one of a run."""
    best = problem_module.evaluate_with_trajectory(mission.problem, np.array(member, dtype=float))
    return format_report(RunResult(mission.problem, best, [], 0.0))


def run_program(program, mission, monkeypatch):
    """Run a whole optimization with the report and plots. Returns the best member."""
    result = optimize(mission.config, new_rng(), lambda progress: None)
    return cli.report(result).best.member


def run_with_progress(mission):
    """Run without a report. Returns the result and all progress events."""
    events = []
    return optimize(mission.config, new_rng(), events.append), events


def run_logged(mission):
    """Run without a report, with the default progress logging."""
    return optimize(mission.config, new_rng())


def command_line(arguments):
    cli.main(arguments)


def speed_changes(config):
    return project_speed_changes(problem_module.build_problem(config))


def command_environment(tests=False):
    """Environment for a separate process that finds the package, and this module, without installing them."""
    folders = [REPO_ROOT / "src"] + [REPO_ROOT / "tests"] * tests
    return {**os.environ, "PYTHONPATH": os.pathsep.join(map(str, folders))}


def add_mission(monkeypatch, name, mission):
    monkeypatch.setitem(MISSIONS, name, mission.config)


# --------------------------------------------------------------------------- #
# Models that learn from evaluations
# --------------------------------------------------------------------------- #


def new_network(sizes, seed=1):
    return network.Network(sizes, np.random.default_rng(seed))


def encode(mission, members):
    return encoding.encode(mission.problem, np.array(members))


def new_regression(hidden, copies=1, seed=1):
    return regression.Regression(hidden, copies, np.random.default_rng(seed))


def new_flow(questions, answers, hidden=(32, 32), seed=1):
    return Flow(questions, answers, hidden, np.random.default_rng(seed))


load_flow = Flow.load
trained_flow = generative.trained_flow
CIRCUMSTANCES, CHOICES = legs.CIRCUMSTANCES, legs.CHOICES


def leg_examples(mission, members):
    """Circumstances and choices of each leg (members, legs, numbers), and the members as the solver used them."""
    results = problem_module.evaluate_all(mission.problem, np.array(members))
    results = [result for result in results if result.dates is not None]
    parts = legs.leg_examples(mission.problem, results)
    parts = [np.swapaxes(part.reshape(mission.legs, len(results), -1), 0, 1) for part in parts]
    return *parts, np.array([result.member for result in results])


def steered(mission, members, draw):
    return legs.steer(mission.problem, new_rng(), np.array(members), draw)


def chained(mission, members):
    """Members with departures that follow from the launch and the flight times."""
    return repair_members(mission.problem, np.array(members))


@contextlib.contextmanager
def failing_integrations(fails):
    """Let the integration fail for the members whose number in a batch gives True."""
    original, owners = problem_module.solve, (problem_module, propellant)

    def solve(solver, setup, members, *workers):
        results = original(solver, setup, members, *workers)
        failed = np.full(setup.legs, FAILED_COST / setup.legs)
        return [Evaluation(FAILED_COST, failed, r.member) if fails(i) else r for i, r in enumerate(results)]

    for owner in owners:
        owner.solve = solve
    try:
        yield
    finally:
        for owner in owners:
            owner.solve = original


# --------------------------------------------------------------------------- #
# Goal propellant
# --------------------------------------------------------------------------- #


def with_segments(spec, segments):
    """Copy of a mission spec with another number of segments per leg."""
    return {**spec, "thrust": {**spec["thrust"], "Nseg": segments}}


def change_goal(mission, goal, **options):
    """Copy of the mission with another goal. ``options`` are those of the second stage."""
    config = copy.deepcopy(mission.config)
    config.goal, config.propellant = goal, PropellantOptions(**options)
    return replace(mission, config=config, problem=replace(mission.problem, mission=config, goal=goal))


def set_parallel(mission, parallel):
    config = replace(mission.config, parallel=parallel)
    return replace(mission, config=config, problem=replace(mission.problem, mission=config))


def loosen_tolerances(mission, factor):
    """Copy of the mission with larger tolerances between the arcs."""
    setup = mission.problem.setup
    return replace(
        mission, problem=replace(mission.problem, setup=setup._replace(tolerances=setup.tolerances * factor))
    )


def mission_with(mission, *, goal, thrust, time_margins):
    """Create a mission again with other options."""
    config = copy.deepcopy(mission.config)
    changes = {} if time_margins is None else {"time_margins": time_margins}
    return replace(config, goal=goal, thrust=replace(config.thrust, **thrust), **changes)


def thrust_preset(name):
    return THRUST[name]


def _made_up(mission, gaps, burned, cost):
    """An evaluation whose arcs miss each other by ``gaps`` tolerances in each leg, which burns shares of the mass."""
    setup, legs = mission.problem.setup, mission.legs
    ends, starts, arrivals = np.ones((legs, 5)), np.ones((legs, 5)), np.ones((legs, 5))
    missed = ends.copy()
    missed[:, 0] += np.array(gaps) * setup.tolerances[0] / np.sqrt(setup.weights[0])
    masses = setup.mass * (1 - np.concatenate(([0], np.cumsum(burned))))
    starts[:, 4], arrivals[:, 4] = masses[:-1], masses[1:]
    leg_costs = np.square(gaps, dtype=float)
    if cost is not None:
        leg_costs[:] = cost / legs
    return Evaluation(float(leg_costs.sum()), leg_costs, None, np.zeros((legs, 2)), ends, missed, starts, arrivals)


def scores_of(mission, gaps, burned, cost=None):
    """Scores of trajectories whose first leg misses by ``gaps`` and burns ``burned``, and whose others do nothing."""
    rest = [0.0] * (mission.legs - 1)
    results = [_made_up(mission, [g, *rest], [b, *rest], cost) for g, b in zip(gaps, burned, strict=True)]
    return mission.problem.scores(results)[0]


def is_closed(mission, gap, burned, cost=None):
    """Whether a trajectory counts as closed whose first leg misses by ``gap`` tolerances and burns ``burned``."""
    rest = [0.0] * (mission.legs - 1)
    return mission.problem.is_closed(_made_up(mission, [gap, *rest], [burned, *rest], cost))


def best_first(mission, gaps, burned):
    """Order in which the second stage takes trajectories, and which of them close with small gaps."""
    rest = [0.0] * (mission.legs - 1)
    results = [_made_up(mission, [g, *rest], [b, *rest], None) for g, b in zip(gaps, burned, strict=True)]
    return propellant._best_first(mission.problem, results)


def gap_cost(mission, member):
    return mission.problem.gap_costs([problem_module.evaluate(mission.problem, np.array(member))])[0]


def edge_of_the_tolerances(mission, member):
    """A member near a closed one that only just closes."""
    change = 1e-3 * (mission.high - mission.low) * np.where(member > (mission.high + mission.low) / 2, -1, 1)
    near, far = 0.0, 1.0
    while gap_cost(mission, member + far * change) <= 1:
        far *= 2
    for _ in range(30):
        middle = (near + far) / 2
        near, far = (middle, far) if gap_cost(mission, member + middle * change) <= 1 else (near, middle)
    return member + near * change


def kept_by_second_stage(mission, member, monkeypatch):
    """Cost of the gaps of the trajectory that SLSQP has kept, before its gaps are closed again, and what it saves."""
    problem = mission.problem
    near = propellant._Neighbourhood(problem, problem.setup, problem.space.low, problem.space.high, member)
    near.close()
    before = near.point.propellant
    monkeypatch.setattr(near, "close", lambda: None)
    near.save_propellant()
    return near.point.gap_cost, before - near.point.propellant


def leg_scores_of(mission, gaps, burned):
    return mission.problem.scores([_made_up(mission, of_legs, burned, None) for of_legs in gaps])[1]


def scores(mission, members):
    return mission.problem.scores([problem_module.evaluate(mission.problem, member) for member in members])[0]


def save_propellant(mission, members):
    """Members after the second stage, and its evaluations."""
    results, evaluations = propellant.save_propellant(mission.problem, members)
    return np.array([result.member for result in results]), evaluations


def steering_genes(mission):
    layout = mission.problem.space.layout
    return [layout.steering_genes(leg) for leg in range(layout.legs)]


def propellant_slopes(mission):
    """Derivatives of every gap and, in the last row, of the propellant, by shares of the ranges at a random place.

    Returns them as the second stage measures them and by central differences of one variable at a time, and which
    variables are dates."""
    problem = mission.problem
    member = random_members(problem, new_rng(), 1)[0]
    near = propellant._Neighbourhood(problem, problem.setup, *problem.space.limits, member)
    values = np.clip(near.point.values, 0.1, 0.9)
    for circle in near.circles:  # controls outside the unit circle are moved back onto it, which has no derivative
        values[circle] = 0.5 + (values[circle] - 0.5) * min(1, 0.95 / np.linalg.norm(2 * values[circle] - 1))
    point = near.measured(near.look(values))
    layout = problem.space.layout
    dates = np.isin(np.flatnonzero(near.free), [0, *(layout.time_of_flight(leg) for leg in range(layout.legs))])
    sizes = np.where(dates, lm.PROBE_DAYS / near.range, 1e-5)
    differences = []
    for change in np.diag(sizes):
        after, before = near.look(values + change), near.look(values - change)
        differences.append([*(after.gaps - before.gaps), after.propellant - before.propellant])
    return np.vstack((point.slopes, point.propellant_slopes)), np.array(differences).T / sizes / 2, dates


def run_monitored(mission, *monitors, seed=1):
    """A run with the real monitors. Returns its result, like ``run_with_progress``."""
    return optimize(mission.config, seed, combine(*monitors))


def as_finished(function, items, workers):
    return map_as_finished(function, items, workers)


def problem_with_goal(mission, goal):
    return replace(mission.problem, goal=goal)


def problem_with_threads(mission, workers):
    return replace(mission.problem, mission=replace(mission.config, parallel=workers > 1, workers=workers))


def island_step(
    migration, island, step, *, score, evaluations, steps=10, algorithms=("DE", "GA"), migrations=2, **more
):
    """What an island tells after a step."""
    return Progress(
        migration,
        migrations,
        island,
        len(algorithms),
        algorithms[island] if island < len(algorithms) else "PROPELLANT",
        more.pop("phase", "generation"),
        step,
        steps,
        score,
        score,
        evaluations,
        best_score=score,
        **more,
    )
