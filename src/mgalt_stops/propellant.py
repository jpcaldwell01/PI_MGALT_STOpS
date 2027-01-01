"""The second stage of a run with the goal 'propellant': closed trajectories that burn as little as possible.

The islands find trajectories that close, which means that their arcs meet within the tolerances. This stage starts
from the best few and lowers the propellant while the arcs keep meeting. It uses SciPy's SLSQP, sequential quadratic
programming, which follows the derivatives of the propellant and of every gap. A trajectory ends in the local optimum
next to it, so different starts give different results.

If the mass flow follows the thrust, less thrust saves propellant step by step. Other engines burn the same at any
thrust above zero, or only know on and off. Then a segment saves nothing until its engine stops, and no derivative
can see that. Such a trajectory is first improved with an engine whose mass flow follows the thrust. It ends up with
full thrust in most segments or none, and little in between. So the weakest segments are switched off for good, as
many as the trajectory can do without, and it is closed and improved again with the real engine.

The engine of the indirect solvers always runs. Their trajectories have no coast arcs, and what they burn depends on
the flight time alone, unless the mass flow follows the power of the solar cells.
"""

import logging
import math
from collections.abc import Sequence
from dataclasses import dataclass, replace
from functools import partial
from threading import Event

import numpy as np
from scipy.optimize import minimize

from mgalt_stops.islands.island import IslandResult
from mgalt_stops.islands.lm import IN_THE_CIRCLE, Probes, bounded_step, find_angles, match_ends
from mgalt_stops.numerics.threads import map_as_finished
from mgalt_stops.problem import Problem, evaluate_with_trajectory
from mgalt_stops.progress import SECOND_STAGE, Progress, ProgressCallback, log_progress
from mgalt_stops.solvers.cost import scaled_gaps
from mgalt_stops.solvers.evaluation import solve
from mgalt_stops.solvers.result import Evaluation
from mgalt_stops.solvers.setup import SEGMENTED

log = logging.getLogger(__name__)

FASTER = 0.01  # share of the flight time that a trajectory must save to be a choice next to one that burns less
SAME = 0.01  # largest difference between members that count as the same, as a share of the range of a variable
MASS_PROBE = 1e-5  # change of the mass at launch that measures its effect, as a share
# Units of SLSQP: a gap of this many tolerances counts as 1, and a share of propellant of 1 as this much
GAP_UNIT = 100
PROPELLANT_UNIT = 10
PRECISION = 1e-7  # in these units
STEPS = 200  # of SLSQP at most. It ends before if nothing has changed for a while:
PATIENCE, LEAST_GAIN = 25, 2e-5  # steps, share of the mass at launch
# Cost of the gaps at which a step of SLSQP counts as closed. Gaps at the edge of the tolerances can save a lot of
# propellant, which the real flight would need. So a result with smaller gaps comes before all with larger ones
SMALL_GAPS = 0.01

# Steps to where the arcs meet, as in the LM island. They end when the gaps cost less than CLOSED or hardly change
CLOSED = 1e-6
CLOSING_STEPS = 60
CLOSING_PATIENCE, LEAST_PROGRESS = 8, 0.05
DAMPING = 1e-3
SWITCHING_TRIES = 6  # numbers of segments that stay on


def least_propellant(
    problem: Problem, results: Sequence[IslandResult], on_progress: ProgressCallback = log_progress
) -> tuple[np.ndarray, int, int]:
    """The best trajectories (choices, variables), how many of them are closed, and the number of evaluations.

    The first burns least, and each of the others arrives sooner than all before it. They come from everything that
    the islands returned and from the second stage. If nothing is closed, there is only the one with the lowest cost.
    """
    mission = problem.mission
    scores = np.concatenate([result.costs for result in results])
    members = np.vstack([result.members for result in results])
    order = np.argsort(scores, kind="stable")
    scores, members = scores[order], members[order]
    starts = _different(problem, members, mission.propellant.starts)
    improved, evaluations = save_propellant(problem, starts, mission.workers if mission.parallel else 1, on_progress)

    others = members[scores < 1]  # once more, as the islands do not say how large the gaps are
    results = improved + (solve(mission.solver, problem.setup, others.copy()) if len(others) else [])
    order, accurate = _best_first(problem, results)
    closed = [i for i in order if accurate[i]] or [i for i in order if problem.is_closed(results[i])]
    members = np.array([result.member for result in results])
    days = np.sum(members[:, problem.setup.genes.time_of_flight], axis=1)
    choices, fastest = [], np.inf
    for i in closed:
        if days[i] <= (1 - FASTER) * fastest:
            choices.append(i)
            fastest = days[i]
    if len(choices) > mission.propellant.choices:
        choices = [choices[int(i)] for i in np.linspace(0, len(choices) - 1, mission.propellant.choices)]
    if not choices:
        log.warning("No trajectory is closed within the tolerances. The result is the one with the lowest cost.")
        return members[order[:1]], 0, evaluations
    return members[choices], len(choices), evaluations


def _best_first(problem, results):
    """Order of the results, and which of them close with small gaps. Those come first, and then the lowest score."""
    scores = problem.scores(results)[0]
    accurate = (scores < 1) & (problem.gap_costs(results) <= SMALL_GAPS)
    return np.lexsort((scores, ~accurate)), accurate


def _different(problem, members, count):
    """The first ``count`` members that are not nearly the same as one before."""
    low, high = problem.space.low, problem.space.high
    size = np.where(high > low, high - low, 1)
    chosen = []
    for member in members:
        if all(np.max(np.abs(member - other) / size) > SAME for other in chosen):
            chosen.append(member)
            if len(chosen) == count:
                break
    return np.array(chosen)


def save_propellant(
    problem: Problem, members: np.ndarray, workers: int = 1, on_progress: ProgressCallback = log_progress
) -> tuple[list[Evaluation], int]:
    """Improve every row of ``members``, each on its own. Returns the results and the number of evaluations.

    Members that are not closed are closed first. If that fails, they come back closer to it, or as they were.
    The result does not depend on ``workers``, the number of threads. Only the order of the progress does.
    """
    results, finished, evaluations = [None] * len(members), [], 0
    start = evaluate_with_trajectory(problem, members[0].copy())  # the best of the islands
    on_progress(_progress(problem, [start], 0, len(members), 0))
    stop = Event()
    for i, (result, count) in map_as_finished(lambda member: _improve(problem, member, stop), members, workers, stop):
        results[i] = result
        finished.append(result)
        evaluations += count
        on_progress(_progress(problem, [start, *finished], len(finished), len(members), evaluations))
    return results, evaluations


def _progress(problem, results, step, steps, evaluations):
    """The state of the second stage for ``on_progress`` after ``step`` trajectories. The newest of ``results`` is last,
    and the best score is that of all of them."""
    options = problem.mission.islands
    scores, _ = problem.scores(results)
    best = int(_best_first(problem, results)[0][0])
    return Progress(
        options.migrations,
        options.migrations,
        len(options.algorithms),
        len(options.algorithms),
        SECOND_STAGE,
        "trajectory",
        step,
        steps,
        float(scores[-1]),
        float(scores[-1]),
        evaluations,
        best_score=float(scores[best]),
        best_trajectory=partial(evaluate_with_trajectory, problem, results[best].member),
        problem=problem,
    )


def _improve(problem, member, stop=None):
    """The best trajectory near ``member``, and the number of evaluations.

    It may leave the limits of the cluster pruning, which are there to help the search, but not those of the mission.
    Gives up if the event ``stop`` is set.
    """
    limits, setup = (problem.space.low, problem.space.high), problem.setup
    start = _Neighbourhood(problem, setup, *limits, member, stop=stop)
    throttles = _throttles(problem)
    follows = setup.variable_thrust and setup.flow_follows_thrust
    if follows or not np.any(limits[0][throttles] == 0):
        original = start.point.evaluation
        start.close()
        if start.is_closed:
            start.save_propellant()
        # Closing the gaps further can burn a little more, and an engine that never stops may not win that back
        results = (start.point.evaluation, original)
        return results[_best_first(problem, results)[0][0]], start.evaluations

    unit = 1 if setup.variable_thrust else setup.thrust  # of the variables: thrust [N], or a switch
    low, high, member = (values.copy() for values in (*limits, member))
    for values in (low, high, member):
        values[throttles] *= unit
    switches = problem.space.switches & ~throttles
    throttled = replace(problem, space=replace(problem.space, switches=switches))
    easy_setup = setup._replace(variable_thrust=True, flow_follows_thrust=True)
    easy = _Neighbourhood(throttled, easy_setup, low, high, member, stop=stop)
    easy.close()
    if not easy.is_closed:
        start.close()
        return start.point.evaluation, start.evaluations + easy.evaluations
    easy.save_propellant()

    member = easy.point.member.copy()
    thrust, can_stop = member[throttles], low[throttles] == 0
    most = np.count_nonzero(thrust > 0)
    fewest = max(math.ceil(np.sum(thrust) / setup.thrust), np.count_nonzero(~can_stop), 1)
    order = np.argsort(np.where(can_stop, -thrust, -np.inf), kind="stable")
    found, closed = [start], 0
    for count in range(fewest, min(most, fewest + SWITCHING_TRIES - 1) + 1):
        off = np.flatnonzero(throttles)[order[count:]]
        switched = member.copy()
        if not setup.variable_thrust:
            switched[throttles] = 1
        switched[off] = 0
        held = np.zeros(len(member), dtype=bool)
        held[off] = True
        real = _Neighbourhood(problem, setup, *limits, switched, held, stop)
        real.close()
        if real.is_closed:
            real.save_propellant()
            closed += 1
        found.append(real)
        if closed == 2:
            break
    if not any(neighbourhood.is_closed for neighbourhood in found):
        start.close()
    evaluations = easy.evaluations + sum(neighbourhood.evaluations for neighbourhood in found)
    results = [neighbourhood.point.evaluation for neighbourhood in found]
    return results[_best_first(problem, results)[0][0]], evaluations


def _throttles(problem):
    """Which variables are the thrust of a segment, or its switch (variables,). None for the indirect solvers."""
    layout = problem.space.layout
    throttles = np.zeros(layout.size, dtype=bool)
    for leg in range(layout.legs if problem.mission.solver in SEGMENTED else 0):
        throttles[layout.steering_genes(leg)] = np.arange(layout.steering) % 2 == 0
    return throttles


@dataclass
class _Point:
    """What is known about one trajectory."""

    values: np.ndarray  # of the free variables, as shares of their range
    member: np.ndarray
    evaluation: Evaluation
    gaps: np.ndarray  # (4 * legs,) in tolerances
    slopes: np.ndarray | None = None  # of the gaps (4 * legs, free variables)
    propellant_slopes: np.ndarray | None = None  # (free variables,)

    @property
    def gap_cost(self):
        """Cost of the gaps, as in ``Problem.is_closed``: at most 1 if it closes."""
        return np.sum(self.gaps**2)

    @property
    def propellant(self):
        """Share of the mass at launch that it burns, 1 if it could not be integrated."""
        return 1.0 if self.evaluation.dates is None else self.evaluation.propellant


class _Settled(Exception):
    """Ends SLSQP."""


class _Stopped(Exception):
    """Ends the work of a thread after Ctrl+C. Nobody waits for its result any more."""


class _Neighbourhood:
    """The trajectories that one can become while some of its variables stay as they are, and the best so far."""

    def __init__(self, problem, setup, low, high, member, held=False, stop=None):
        self.problem, self.setup, self.start = problem, setup, member
        layout = self.layout = problem.space.layout
        self.free = (high > low) & ~problem.space.switches & np.logical_not(held)
        self.free[[layout.departure(leg) for leg in range(1, layout.legs)]] = False  # follow from the flight times
        self.low, self.range = low[self.free], (high - low)[self.free]
        self.turns = (find_angles(problem) & (high - low == 360))[self.free]
        self.probes = Probes(problem, low, high, self.free)
        # Which arcs every variable that is probed moves on its own (variables, arcs), none for dates
        arcs_of = [arcs or () for group in self.probes.groups for _, arcs in group]
        self.own_arcs = np.zeros((len(arcs_of), 2 * layout.legs), dtype=bool)
        for own, arcs in zip(self.own_arcs, arcs_of, strict=True):
            own[[2 * leg + side for leg, side in arcs]] = True
        places = np.cumsum(self.free) - 1
        self.circles = [places[layout.controls(leg)] for leg in range(layout.legs - 1)]
        self.evaluations, self.last, self.stop = 0, None, stop
        self.point = self.look((member[self.free] - self.low) / self.range)

    @property
    def is_closed(self):
        return self.point.gap_cost <= 1 and self.point.propellant < 1

    def look(self, values) -> _Point:
        """The trajectory with these variables. The last one is remembered, because SLSQP asks for it in parts."""
        if self.last is not None and np.array_equal(values, self.last.values):
            return self.last
        member, layout = self.start.copy(), self.layout
        member[self.free] = self.low + np.where(self.turns, values % 1, np.clip(values, 0, 1)) * self.range
        flights = member[self.setup.genes.time_of_flight]
        member[self.setup.genes.departure[1:]] = member[0] + np.cumsum(flights[:-1])
        for leg in range(layout.legs - 1):
            controls = member[layout.controls(leg)]
            controls *= min(1, IN_THE_CIRCLE / max(np.linalg.norm(controls), 1e-300))
        evaluation = self._solve(member[None])[0]
        ends = match_ends([evaluation], layout.legs)[0]
        gaps = np.nan_to_num(scaled_gaps(self.setup, ends[:, 0] - ends[:, 1]).ravel(), nan=1e6)
        self.last = _Point(np.array(values), member, evaluation, gaps)
        return self.last

    def _solve(self, members, setup=None):
        """Evaluate members (members, genes), and count them."""
        if self.stop and self.stop.is_set():
            raise _Stopped
        self.evaluations += len(members)
        return solve(self.problem.mission.solver, setup or self.setup, members)

    def measured(self, point) -> _Point:
        """The same point with its derivatives."""
        if point.slopes is None:
            slopes, propellant_slopes = self._slopes(point)
            point.slopes = slopes[:, self.free] * self.range
            point.propellant_slopes = propellant_slopes[self.free] * self.range
        return point

    def _slopes(self, point):
        """Derivatives of the gaps (4 * legs, variables) and of the share of propellant (variables,).

        As in ``Probes.slopes``, one evaluation serves a variable of every arc. But what an arc burns also changes the
        mass of the spacecraft in all later arcs. One more evaluation, with another mass at launch, shows
        what that does to each arc. So the effect of every variable can be told apart.
        """
        setup, legs, count = self.setup, self.layout.legs, self.layout.size
        probes, changes = self.probes.members(point.member[None])
        lighter = setup._replace(mass=setup.mass * (1 - MASS_PROBE))
        seen = [point.evaluation, *self._solve(point.member[None].copy(), lighter), *self._solve(probes)]
        if any(evaluation.dates is None for evaluation in seen):
            return np.zeros((4 * legs, count)), np.zeros(count)

        # By evaluation and arc, in the order of the flight: how much the end of an arc has moved, and how much the
        # mass has changed before and after it. A backward arc also counts from the match point on
        ends = match_ends(seen, legs)
        moved = scaled_gaps(setup, ends - ends[:1])
        moved[:, :, 1] *= -1  # the gap is the forward end minus the backward one
        moved = moved.reshape(len(seen), 2 * legs, 4)
        masses = [[e.forward_start[:, 4], e.forward_end[:, 4], e.backward_start[:, 4]] for e in seen]
        start, match, end = np.moveaxis(np.array(masses) - np.array(masses[:1]), 1, 0)
        before = np.stack((start, match), axis=2).reshape(len(seen), 2 * legs)
        after = np.stack((match, end), axis=2).reshape(len(seen), 2 * legs)
        by_mass, kept = moved[1] / before[1][:, None], after[1] / before[1]

        slopes, mass_slopes = np.zeros((2 * legs, 4, count)), np.zeros(count)
        groups, genes = self.probes.changed[0] + 2, self.probes.changed[1]
        change = np.zeros(len(genes))  # of the mass that reaches an arc, for each variable
        for arc in range(2 * legs):
            own, by_group = self.own_arcs[:, arc], before[groups, arc]
            slopes[arc][:, genes] = np.outer(by_mass[arc], change - own * by_group) + own * moved[groups, arc].T
            change = kept[arc] * (change - own * by_group) + own * after[groups, arc]
        mass_slopes[genes] = change
        for i, group in enumerate(self.probes.groups, 2):
            for gene, arcs in group:
                if arcs is None:  # a date, which moves everything
                    slopes[:, :, gene], mass_slopes[gene] = moved[i], after[i, -1]
        changes = np.where(changes[0] == 0, 1, changes[0])  # of variables that are fixed, and have slopes of zero
        slopes = (slopes[::2] + slopes[1::2]).reshape(4 * legs, count) / changes
        return slopes, -mass_slopes / changes / setup.mass

    def close(self):
        """Move to where the arcs meet."""
        point, stalled, damping, growth = self.point, 0, None, 2
        for _ in range(CLOSING_STEPS):
            if point.gap_cost < CLOSED or stalled == CLOSING_PATIENCE:
                break
            self.measured(point)
            if damping is None:
                damping = DAMPING * np.max(np.sum(point.slopes**2, axis=1))
            step, _ = bounded_step(
                point.values[None], point.gaps[None], point.slopes[None], np.array([damping]), self.turns
            )
            tried = self.look(point.values + step[0])
            stalled = 0 if tried.gap_cost < (1 - LEAST_PROGRESS) * point.gap_cost else stalled + 1
            if tried.gap_cost < point.gap_cost:
                point, damping, growth = tried, damping / 3, 2
            else:
                damping, growth = damping * growth, growth * 2
        self.point = point

    def save_propellant(self):
        """Burn less while the arcs keep meeting. Then close what is left of the gaps."""
        start = best = self.point
        lowest = []  # after every step

        def keep_best(values):
            nonlocal best
            point = self.look(values)
            if point.gap_cost < SMALL_GAPS and point.propellant < best.propellant:
                best = point
            lowest.append(best.propellant)
            if best is not start and len(lowest) > PATIENCE and lowest[-PATIENCE - 1] - lowest[-1] < LEAST_GAIN:
                raise _Settled

        constraints = [
            {
                "type": "eq",
                "fun": lambda values: self.look(values).gaps / GAP_UNIT,
                "jac": lambda values: self.measured(self.look(values)).slopes / GAP_UNIT,
            }
        ]
        if self.circles:
            constraints.append({"type": "ineq", "fun": self._inside, "jac": self._inside_slopes})
        try:
            minimize(
                lambda values: PROPELLANT_UNIT * self.look(values).propellant,
                start.values,
                jac=lambda values: PROPELLANT_UNIT * self.measured(self.look(values)).propellant_slopes,
                method="SLSQP",
                bounds=[(v - 1, v + 1) if turns else (0, 1) for v, turns in zip(start.values, self.turns, strict=True)],
                constraints=constraints,
                options={"maxiter": STEPS, "ftol": PRECISION},
                callback=keep_best,
            )
        except _Settled:
            pass
        self.point = best
        self.close()
        if not self.point.propellant < start.propellant:
            self.point = start

    def _inside(self, values):
        """For each flyby, how far its controls are inside the unit circle."""
        return np.array([0.9999 - np.sum((2 * values[circle] - 1) ** 2) for circle in self.circles])

    def _inside_slopes(self, values):
        """Derivatives of ``_inside``, one row for each flyby."""
        slopes = np.zeros((len(self.circles), len(values)))
        for row, circle in zip(slopes, self.circles, strict=True):
            row[circle] = -4 * (2 * values[circle] - 1)
        return slopes
