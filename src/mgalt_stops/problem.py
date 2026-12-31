"""A mission prepared for a run: planet data, limits, solver input and what the islands learn."""

from collections.abc import Sequence
from dataclasses import dataclass, replace

import numpy as np
from joblib import Parallel, delayed

from mgalt_stops.config import Mission
from mgalt_stops.ephemeris.constants import BODIES
from mgalt_stops.ephemeris.tables import Ephemeris, load_ephemeris
from mgalt_stops.islands.best_legs import BestLegs
from mgalt_stops.search_space import SearchSpace, search_space
from mgalt_stops.solvers.direct import solve_direct
from mgalt_stops.solvers.indirect import solve_indirect
from mgalt_stops.solvers.result import Evaluation
from mgalt_stops.solvers.setup import DIRECT, SolverSetup


@dataclass
class Problem:
    mission: Mission
    setup: SolverSetup
    space: SearchSpace
    best_legs: BestLegs
    clusters_found: bool | None = None  # by cluster pruning, None if it has not run


def build_problem(mission: Mission) -> Problem:
    ephemeris = load_ephemeris(mission.bodies, *mission.date_span)
    space = search_space(mission, ephemeris)
    return Problem(mission, solver_setup(mission, ephemeris), space, BestLegs(mission.legs))


def solver_setup(mission: Mission, ephemeris: Ephemeris) -> SolverSetup:
    bodies = [BODIES[name] for name in mission.bodies]
    thrust, cost = mission.thrust, mission.cost
    return SolverSetup(
        legs=mission.legs,
        ephemeris=ephemeris,
        body_mu=np.array([body.mu for body in bodies]),
        min_flyby_radius=np.array([body.min_flyby_radius for body in bodies]),
        soi_radius=np.array([body.soi_diameter / 2 for body in bodies]),
        segments=thrust.segments,
        mass=thrust.mass,
        thrust=max(thrust.thrust) if thrust.method == "variable" else thrust.thrust,
        variable_thrust=thrust.method == "variable",
        mass_flow=thrust.mass_flow,
        duty_cycle=thrust.duty_cycle if thrust.duty_cycle_method == "constant" else None,
        launch_dv=(thrust.launch_dv_radial, thrust.launch_dv_tangential),
        tolerances=(
            cost.radius_tolerance,
            cost.angle_tolerance,
            cost.radial_velocity_tolerance,
            cost.tangential_velocity_tolerance,
        ),
        weights=(cost.radius_weight, cost.angle_weight, cost.radial_velocity_weight, cost.tangential_velocity_weight),
        time_weight=cost.time_weight,
        time_tolerance=cost.time_tolerance,
        times_of_flight=np.array(mission.times_of_flight),
        control_step=cost.control_step,
    )


def solve(solver: str, setup: SolverSetup, member: np.ndarray) -> Evaluation:
    return solve_direct(setup, member) if solver == DIRECT else solve_indirect(setup, member)


def evaluate(problem: Problem, member: np.ndarray) -> Evaluation:
    """Solve the trajectory of one member."""
    return solve(problem.mission.solver, problem.setup, member)


def evaluate_all(problem: Problem, members: np.ndarray) -> list[Evaluation]:
    """Evaluate every row, in parallel if the mission says so. The results leave out the trajectories.

    Known issue: only serial runs write the limited flyby controls back to ``members``. The cost
    is the same either way, but the algorithms continue from different variables.
    """
    mission = problem.mission
    if mission.parallel:
        return Parallel(n_jobs=mission.workers)(delayed(_summary)(mission.solver, problem.setup, m) for m in members)
    results = []
    for member in members:
        results.append(_summary(mission.solver, problem.setup, member))
        member[:] = results[-1].member
    return results


def _summary(solver, setup, member):
    return replace(solve(solver, setup, member), legs=())


def costs_of(results: Sequence[Evaluation]) -> tuple[np.ndarray, np.ndarray]:
    """Costs (members,) and leg costs (members, legs)."""
    return np.array([r.cost for r in results], dtype=float), np.array([r.leg_costs for r in results], dtype=float)
