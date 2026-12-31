"""Evaluation of members: the connection between the compiled solvers and the rest of the package."""

from dataclasses import replace

import numpy as np

from mgalt_stops.ephemeris.state import body_state
from mgalt_stops.numerics.threads import map_threads
from mgalt_stops.solvers.direct import sample_direct, solve_direct
from mgalt_stops.solvers.indirect import sample_indirect, solve_indirect
from mgalt_stops.solvers.result import Arc, Evaluation, Leg, SegmentedArc
from mgalt_stops.solvers.setup import DIRECT, TU, SolverSetup
from mgalt_stops.solvers.shooting import BACKWARD_END, BACKWARD_START, FAILURE_COST, FORWARD_END, FORWARD_START

SAMPLES = 400  # points for plots: per arc of the indirect solver, per segment of the direct one
BATCH = 5  # members that a thread takes at once


def solve(solver: str, setup: SolverSetup, members: np.ndarray, workers: int = 1) -> list[Evaluation]:
    """Evaluate every row of ``members``. Limits their flyby controls to the unit circle in place.

    The result does not depend on ``workers``, the number of threads (-1 for one per core).
    """
    count = len(members)
    rows = np.ascontiguousarray(members, dtype=float)  # the only kind of array that the solvers are compiled for
    states = np.empty((count, setup.legs, 4, 5))
    leg_costs = np.empty((count, setup.legs))
    solved = np.empty(count, dtype=bool)
    solve_members = solve_direct if solver == DIRECT else solve_indirect
    size = max(count, 1) if workers == 1 else BATCH

    def solve_batch(first):
        batch = slice(first, first + size)
        solve_members(setup, rows[batch], states[batch], leg_costs[batch], solved[batch])

    for _ in map_threads(solve_batch, range(0, count, size), workers):
        pass
    members[:] = rows
    dates = _dates(setup, members)
    return [_evaluation(*of_member) for of_member in zip(members, dates, states, leg_costs, solved, strict=True)]


def _dates(setup, members):
    """Departure and arrival of each leg, Julian dates (members, legs, 2)."""
    departures = members[:, setup.genes.departure]
    return np.stack((departures, departures + members[:, setup.genes.time_of_flight]), axis=2)


def _evaluation(member, dates, states, leg_costs, solved):
    if not solved:
        return Evaluation(FAILURE_COST, leg_costs, member.copy())
    return Evaluation(
        float(np.sum(leg_costs)),
        leg_costs,
        member.copy(),
        dates,
        forward_end=states[:, FORWARD_END],
        backward_end=states[:, BACKWARD_END],
        forward_start=states[:, FORWARD_START],
        backward_start=states[:, BACKWARD_START],
    )


def with_trajectory(solver: str, setup: SolverSetup, evaluation: Evaluation) -> Evaluation:
    """The evaluation with its trajectory. It repeats the integration, and keeps points for plots."""
    if evaluation.dates is None:
        return evaluation
    trace = _trace_direct if solver == DIRECT else _trace_indirect
    legs = []
    for leg, (departure, arrival) in enumerate(evaluation.dates):
        half_time = evaluation.member[setup.genes.time_of_flight[leg]] * 86400 / TU / 2
        legs.append(
            Leg(
                departure,
                arrival,
                np.concatenate(body_state(setup.ephemeris, departure, leg)),
                np.concatenate(body_state(setup.ephemeris, arrival, leg + 1)),
                trace(setup, evaluation.member, leg, True, evaluation.forward_start[leg], half_time),
                trace(setup, evaluation.member, leg, False, evaluation.backward_start[leg], half_time),
            )
        )
    return replace(evaluation, legs=tuple(legs))


def _trace_indirect(setup, member, leg, is_forward, start, half_time):
    states = np.empty((SAMPLES, 8))
    duration = half_time if is_forward else -half_time
    sample_indirect(setup, member, leg, is_forward, start, duration, states)
    return Arc(np.linspace(0 if is_forward else half_time, half_time if is_forward else 0, SAMPLES), states)


def _trace_direct(setup, member, leg, is_forward, start, half_time):
    half = setup.segments // 2
    states = np.empty((half, SAMPLES, 5))
    duration = half_time if is_forward else -half_time
    sample_direct(setup, member, leg, is_forward, start, duration, states)

    first = setup.genes.steering[leg]
    genes = member[first : first + 2 * setup.segments].reshape(-1, 2)
    genes = genes[:half] if is_forward else genes[half:][::-1]
    edges = np.linspace(0 if is_forward else half_time, half_time if is_forward else 0, half + 1)
    segment_times = np.column_stack((edges[:-1], edges[1:]))
    times = np.linspace(edges[:-1], edges[1:], SAMPLES, axis=1).ravel()
    return SegmentedArc(times, states.reshape(-1, 5), segment_times, states[:, 0], genes[:, 0], genes[:, 1])
