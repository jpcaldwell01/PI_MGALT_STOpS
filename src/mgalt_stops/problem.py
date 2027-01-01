"""A mission prepared for a run: planet data, limits, solver input and what the islands learn."""

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from mgalt_stops.config import Mission
from mgalt_stops.ephemeris.constants import BODIES
from mgalt_stops.ephemeris.download import planet_file
from mgalt_stops.ephemeris.spk import sample_spk
from mgalt_stops.ephemeris.tables import Ephemeris, load_ephemeris
from mgalt_stops.islands.best_legs import BestLegs
from mgalt_stops.learning.experience import Experience
from mgalt_stops.search_space import SearchSpace, search_space
from mgalt_stops.solvers.cost import scaled_gaps
from mgalt_stops.solvers.evaluation import solve, with_trajectory
from mgalt_stops.solvers.layout import GeneLayout
from mgalt_stops.solvers.result import Evaluation
from mgalt_stops.solvers.setup import FORWARD_ONLY, SolverSetup

LEARNING = ("SURROGATE", "GENERATIVE")  # islands that need the experience of the others


@dataclass
class Problem:
    """A mission that is ready to be solved. All islands of a run share it.

    While they run, they add to ``best_legs`` and ``experience``, and cluster pruning makes the limits in ``space``
    smaller.
    """

    mission: Mission
    setup: SolverSetup
    space: SearchSpace
    best_legs: BestLegs
    clusters_found: bool | None = None  # by cluster pruning, None if it has not run
    experience: Experience | None = None  # finished descents, if an island learns from them
    goal: str = "cost"  # see ``Mission``

    def is_closed(self, evaluation: Evaluation) -> bool:
        """Whether the arcs of a trajectory meet within the tolerances: their gaps cost at most 1, whatever the
        difference from the wanted flight times costs. If it burns more than its mass, it does not count either."""
        return bool(self.gap_costs([evaluation])[0] <= 1 and evaluation.propellant < 1)

    def gap_costs(self, results: Sequence[Evaluation]) -> np.ndarray:
        """Costs of the gaps of each trajectory (members,), without the part for the flight times."""
        return _gap_costs(self.setup, results).sum(axis=1)

    def scores(self, results: Sequence[Evaluation]) -> tuple[np.ndarray, np.ndarray]:
        """What decides which trajectory is better: scores (members,) and leg scores (members, legs), best is lowest.

        With the goal 'cost' they are the costs. With the goal 'propellant', the score of a closed trajectory, see
        ``is_closed``, is the share of the mass at launch that it burns. It is below 1, and every open trajectory
        costs more than 1. So closed ones come first, those that burn least in front, and then open ones by their cost.

        In the same way, a leg is closed if its gaps cost no more than an equal part of 1. Its score is then the
        same part of the share that it burns.
        """
        costs, leg_costs = costs_of(results)
        if self.goal == "cost":
            return costs, leg_costs
        gap_costs, legs = _gap_costs(self.setup, results), self.setup.legs
        burned, leg_burned = np.full(len(results), np.inf), np.full((len(results), legs), np.inf)
        for i, result in enumerate(results):
            if result.dates is not None:
                burned[i] = result.propellant
                leg_burned[i] = (result.forward_start[:, 4] - result.backward_start[:, 4]) / self.setup.mass
        # A flight that burns more than its mass is as bad as an open one
        burned[burned >= 1], leg_burned[leg_burned >= 1] = np.inf, np.inf
        return (
            np.where(gap_costs.sum(axis=1) <= 1, np.minimum(burned, 1 + costs), costs),
            np.where(gap_costs <= 1 / legs, np.minimum(leg_burned, 1 + leg_costs) / legs, leg_costs),
        )


def build_problem(mission: Mission) -> Problem:
    """Load the planet data of a mission, set the limits of its variables and prepare the input of the solver."""
    if mission.ephemeris == "jplEphem":
        ephemeris = sample_spk(mission.ephemeris_file, mission.bodies, *mission.date_span)
    elif mission.ephemeris == "JPL_Horizons" or mission.in_tables:
        ephemeris = load_ephemeris(mission.bodies, *mission.date_span)
    else:
        ephemeris = sample_spk(planet_file(), mission.bodies, *mission.date_span)
    space = search_space(mission, ephemeris)
    setup = solver_setup(mission, ephemeris, space.layout)
    learns = any(name in LEARNING for name in mission.islands.algorithms)
    experience = Experience(space.layout.size) if learns else None
    return Problem(mission, setup, space, BestLegs(mission.legs), experience=experience, goal=mission.goal)


def solver_setup(mission: Mission, ephemeris: Ephemeris, layout: GeneLayout) -> SolverSetup:
    """The numbers of a mission that the compiled solvers need, in the units of ``SolverSetup``."""
    bodies = [BODIES[name] for name in mission.bodies]
    thrust, cost = mission.thrust, mission.cost
    return SolverSetup(
        legs=mission.legs,
        genes=layout.table(),
        ephemeris=ephemeris,
        body_mu=_floats(body.mu for body in bodies),
        min_flyby_radius=_floats(body.min_flyby_radius for body in bodies),
        soi_radius=_floats(body.soi_radius for body in bodies),
        segments=thrust.segments,
        mass=float(thrust.mass),
        thrust=float(thrust.full_thrust),
        variable_thrust=thrust.method == "variable",
        mass_flow=float(thrust.full_mass_flow),
        flow_follows_thrust=thrust.mass_flow_method == "equation",
        solar_power=thrust.method == "equation",
        duty_cycle=_duty_cycle(mission),
        launch_dv=_floats((thrust.launch_dv_radial, thrust.launch_dv_tangential)),
        tolerances=_floats(
            (
                cost.radius_tolerance,
                cost.angle_tolerance,
                cost.radial_velocity_tolerance,
                cost.tangential_velocity_tolerance,
            )
        ),
        weights=_floats(
            (cost.radius_weight, cost.angle_weight, cost.radial_velocity_weight, cost.tangential_velocity_weight)
        ),
        time_weight=float(cost.time_weight),
        time_tolerance=float(cost.time_tolerance),
        times_of_flight=_floats(mission.times_of_flight),
        control_step=float(cost.control_step),
    )


def _duty_cycle(mission):
    """Only used for flybys."""
    if mission.solver in FORWARD_ONLY or mission.thrust.duty_cycle_method == "calculated":
        return np.nan
    return float(mission.thrust.duty_cycle)


def _floats(values):
    """Values as an array of floats, as the compiled solvers expect them."""
    return np.array(list(values), dtype=float)


def evaluate(problem: Problem, member: np.ndarray) -> Evaluation:
    """Costs and match points of one member."""
    return solve(problem.mission.solver, problem.setup, np.array([member], dtype=float))[0]


def evaluate_with_trajectory(problem: Problem, member: np.ndarray) -> Evaluation:
    """Like ``evaluate``, with the points of the trajectory for plots and reports."""
    return with_trajectory(problem.mission.solver, problem.setup, evaluate(problem, member))


def evaluate_all(problem: Problem, members: np.ndarray) -> list[Evaluation]:
    """Evaluate every row, on several cores if the mission says so.

    Changes ``members`` to what the costs belong to: with the flyby controls limited to the unit circle.
    """
    mission = problem.mission
    return solve(mission.solver, problem.setup, members, mission.workers if mission.parallel else 1)


def costs_of(results: Sequence[Evaluation]) -> tuple[np.ndarray, np.ndarray]:
    """Costs (members,) and leg costs (members, legs)."""
    return np.array([r.cost for r in results], dtype=float), np.array([r.leg_costs for r in results], dtype=float)


def _gap_costs(setup, results):
    """Costs of the legs (members, legs) without the part for the flight time."""
    leg_costs = costs_of(results)[1]
    if setup.time_weight:
        for i, result in enumerate(results):
            if result.dates is not None:
                gaps = scaled_gaps(setup, result.forward_end[:, :4] - result.backward_end[:, :4])
                leg_costs[i] = np.sum(gaps**2, axis=1)
    return leg_costs
