"""Evaluation of members: the connection between the compiled solvers and the rest of the package."""

from dataclasses import replace

import numpy as np

from mgalt_stops.ephemeris.state import body_state
from mgalt_stops.numerics.threads import map_threads
from mgalt_stops.solvers.direct import sample_direct, solve_direct, solve_lt_direct
from mgalt_stops.solvers.indirect import sample_free, sample_indirect, solve_indirect, solve_lt_indirect
from mgalt_stops.solvers.result import Arc, Evaluation, Leg, SegmentedArc
from mgalt_stops.solvers.setup import (
    DIRECT,
    FORWARD_ONLY,
    INDIRECT,
    LT_DIRECT,
    LT_INDIRECT,
    SEGMENTED,
    TU,
    SolverSetup,
)
from mgalt_stops.solvers.shooting import BACKWARD_END, BACKWARD_START, FAILURE_COST, FORWARD_END, FORWARD_START

SAMPLES = 400  # points for plots: per arc of the indirect solver, per segment of the direct one
BATCH = 5  # members that a thread takes at once

SOLVERS = {
    INDIRECT: solve_indirect,
    DIRECT: solve_direct,
    LT_INDIRECT: solve_lt_indirect,
    LT_DIRECT: solve_lt_direct,
}


def solve(solver: str, setup: SolverSetup, members: np.ndarray, workers: int = 1) -> list[Evaluation]:
    """Evaluate every row of ``members``. Limits their flyby controls to the unit circle in place.

    The result does not depend on ``workers``, the number of threads (-1 for one per core).
    """
    count = len(members)
    rows = np.ascontiguousarray(members, dtype=float)  # the only kind of array that the solvers are compiled for
    states = np.empty((count, setup.legs, 4, 5))
    leg_costs = np.empty((count, setup.legs))
    solved = np.empty(count, dtype=bool)
    solve_members = SOLVERS[solver]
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
    """What the solver has found for one member, and ``FAILURE_COST`` if it could not integrate it."""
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


def with_trajectory(solver: str, setup: SolverSetup, evaluation: Evaluation, samples: int = SAMPLES) -> Evaluation:
    """The evaluation with its trajectory. It repeats the integration, and keeps points for plots.

    ``samples`` is their number per arc, or per segment if the solver has segments.
    """
    if evaluation.dates is None:
        return evaluation
    legs = []
    for leg, (departure, arrival) in enumerate(evaluation.dates):
        flight_time = evaluation.member[setup.genes.time_of_flight[leg]] * 86400 / TU
        forward_start, backward_start = evaluation.forward_start[leg], evaluation.backward_start[leg]
        if solver in FORWARD_ONLY:
            forward, backward = (
                _trace(solver, setup, evaluation.member, leg, forward_start, 0, flight_time, samples),
                None,
            )
        else:
            match = flight_time / 2
            forward = _trace(solver, setup, evaluation.member, leg, forward_start, 0, match, samples)
            backward = _trace(solver, setup, evaluation.member, leg, backward_start, match, 0, samples)
        legs.append(
            Leg(
                departure,
                arrival,
                np.concatenate(body_state(setup.ephemeris, departure, leg)),
                np.concatenate(body_state(setup.ephemeris, arrival, leg + 1)),
                forward,
                backward,
            )
        )
    return replace(evaluation, legs=tuple(legs))


def _trace(solver, setup, member, leg, start, first, last, samples):
    """The arc that starts with the state ``start`` at the time ``first`` and ends at ``last``.

    It is a forward arc if ``first`` is 0. The times of a backward arc count down to 0 at the match point.
    """
    is_forward = first == 0
    if solver not in SEGMENTED:
        states = np.empty((samples, 8))
        sample_arc = sample_free if solver == LT_INDIRECT else sample_indirect
        sample_arc(setup, member, leg, is_forward, start, last - first, states)
        return Arc(np.linspace(first, last, samples), states)

    first_gene = setup.genes.steering[leg]
    genes = member[first_gene : first_gene + 2 * setup.segments].reshape(-1, 2)
    if solver not in FORWARD_ONLY:
        half = setup.segments // 2
        genes = genes[:half] if is_forward else genes[half:][::-1]
    states = np.empty((len(genes), samples, 5))
    sample_direct(setup, member, leg, is_forward, start, last - first, states)

    edges = np.linspace(first, last, len(genes) + 1)
    segment_times = np.column_stack((edges[:-1], edges[1:]))
    times = np.linspace(edges[:-1], edges[1:], samples, axis=1).ravel()
    return SegmentedArc(times, states.reshape(-1, 5), segment_times, states[:, 0], genes[:, 0], genes[:, 1])
