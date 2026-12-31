"""Monotonic basin hopping island.

A global search evaluates many random members. If the arcs of a member meet closely enough
it is feasible, and the basin around it is explored by small random changes. A local search
then repeats this with new members around the best basins.
"""

import numpy as np
from joblib import Parallel, delayed

from mgalt_stops.islands.best_legs import departure_order, substitute_last_leg
from mgalt_stops.islands.dates import repair_dates
from mgalt_stops.islands.island import IslandResult, IslandRun
from mgalt_stops.islands.population import random_members
from mgalt_stops.islands.random import random_float
from mgalt_stops.islands.sharing import BestSolutions
from mgalt_stops.problem import costs_of, evaluate, evaluate_all
from mgalt_stops.solvers.setup import DIRECT

KEEP = 100  # best members of a search that are checked for feasibility
CHUNK = 100  # members evaluated between two progress reports


def run_mbh(run: IslandRun) -> IslandResult:
    problem, options = run.problem, run.problem.mission.mbh
    members = starting_members(problem, run.rng)
    if problem.mission.best_leg_tracking:
        _substitute_legs(problem, run.rng, members)
    members = run.add_shared(members)

    costs, members, leg_costs, feasible = _search(run, members, "global", options.global_tries, 1)
    problem.best_legs.remember(members, leg_costs)
    run.record(costs, leg_costs)
    if feasible.any():
        around = members[feasible][np.argsort(costs[feasible])[: options.max_clusters]]
        percent = options.perturbation_percent[run.migration] / 2
        local = np.array(
            [perturb(problem, run.rng, member, percent) for member in around for _ in range(options.local_members)]
        )
        local_costs, local, local_leg_costs, _ = _search(run, local, "local", options.local_tries, 2)
        run.record(local_costs, local_leg_costs)
        costs, members = np.concatenate((costs, local_costs)), np.vstack((members, local))

    run.best_costs, run.mean_costs = [min(costs)], [np.mean(costs)]
    best = BestSolutions(*members.shape)
    best.update(costs, members)
    return run.finish(best)


def starting_members(problem, rng):
    members = random_members(problem, rng, problem.mission.mbh.global_members)
    layout = problem.space.layout
    if problem.mission.solver == DIRECT and layout.legs > 2 and layout.stride != 65:
        raise NotImplementedError("MBH with the direct solver and more than two legs needs 30 segments")
    return members


def _substitute_legs(problem, rng, members):
    """Reuse remembered legs. Known issues: the dates are not repaired afterwards, and of the
    legs before the last one only the first is ever replaced."""
    memory, order = problem.best_legs, departure_order(members[0], problem.setup.legs)
    for i in range(len(order) - 1, 0, -1):
        for member in members:
            if rng.random() <= memory.probability and i == len(order) - 1 and memory.members[0]:
                genes = slice(order[i], order[i - 1])
                member[genes] = memory.pick(rng, 0)[genes]
    for member in members:
        substitute_last_leg(memory, rng, member, order)


def _search(run, members, name, tries, loop):
    """Evaluate all members, keep the best and explore the basins of the feasible ones.

    Returns costs, members, leg costs, and which of them started out feasible.
    """
    problem, options = run.problem, run.problem.mission.mbh
    results = []
    steps = -(-len(members) // CHUNK)
    for step in range(steps):
        chunk = members[step * CHUNK : (step + 1) * CHUNK]
        results += evaluate_all(problem, chunk)
        run.evaluations += len(chunk)
        run.report(f"{name} search", step + 1, steps, [r.cost for r in results[step * CHUNK :]])

    costs, leg_costs = costs_of(results)
    kept = np.sort(np.argsort(costs)[:KEEP])
    costs, leg_costs, members = costs[kept], leg_costs[kept], members[kept]
    tolerance = options.feasibility_tolerance * options.feasibility_percent[run.migration]
    feasible = np.array([_is_feasible(problem, results[i], tolerance) for i in kept])

    starts = np.flatnonzero(feasible)
    spread = options.perturbation_percent[run.migration] / loop
    if problem.mission.parallel:
        # As a generator, so that the progress of each basin is reported when it is done
        basins = Parallel(n_jobs=problem.mission.workers, return_as="generator")(
            delayed(explore_basin)(problem, rng, costs[i], members[i], leg_costs[i], tries, tolerance, spread)
            for i, rng in zip(starts, run.rng.spawn(len(starts)), strict=True)
        )
    else:
        basins = (
            explore_basin(problem, run.rng, costs[i], members[i], leg_costs[i], tries, tolerance, spread)
            for i in starts
        )
    for step, (i, basin) in enumerate(zip(starts, basins, strict=True)):
        costs[i], members[i], leg_costs[i], evaluations = basin
        run.evaluations += evaluations
        run.report(f"{name} basins", step + 1, len(starts), costs[starts[: step + 1]])
    return costs, members, leg_costs, feasible


def explore_basin(problem, rng, cost, member, leg_costs, tries, tolerance, spread):
    """Change a member at random and move on whenever the result is feasible and better.

    Each success halves the tolerance and the size of the changes. Ends after ``tries``
    failures in a row. Returns the cost, member, leg costs and number of evaluations.
    """
    failures = evaluations = 0
    while failures < tries:
        evaluations += 1
        result = evaluate(problem, perturb(problem, rng, member, spread))
        if _is_feasible(problem, result, tolerance) and result.cost < cost:
            cost, member, leg_costs = result.cost, result.member, result.leg_costs
            failures = 0
            tolerance, spread = tolerance / 2, spread / 2
        else:
            failures += 1
    return cost, member, leg_costs, evaluations


def perturb(problem, rng, member, percent):
    """Change every variable by up to ``percent`` of its value, and departure dates by up to
    ``percent`` of their window."""
    space, layout = problem.space, problem.space.layout
    change = member * percent
    for gene in (layout.departure(leg) for leg in range(layout.legs)):
        change[gene] = (space.high[gene] - space.low[gene]) * percent
    changed = random_float(rng, member - change, member + change, len(member))
    return repair_dates(problem, np.clip(changed, space.low, space.high))


def _is_feasible(problem, result, tolerance):
    legs = feasible_legs(problem, result, tolerance)
    return all(legs) if problem.mission.mbh.all_legs_feasible else any(legs)


def feasible_legs(problem, result, tolerance):
    """For each leg, whether both arcs meet within ``tolerance`` [DU, DU/TU] at the match point.

    No leg is feasible if a date lies outside the limits or the integration failed.
    """
    layout, (low, high) = problem.space.layout, problem.space.limits
    if result.dates is None:
        return [False] * layout.legs
    for leg, (departure, arrival) in enumerate(result.dates):
        start, days = layout.departure(leg), layout.time_of_flight(leg)
        in_window = low[start] <= departure <= high[start]
        if not (in_window and low[start] + low[days] <= arrival <= high[start] + high[days]):
            return [False] * layout.legs
    # Radius, radial and tangential velocity have to agree, and the angle in its sign only
    gaps = np.abs(result.forward_end - result.backward_end)[:, [0, 2, 3]]
    same_side = np.all(np.sign(result.forward_end[:, :2]) == np.sign(result.backward_end[:, :2]), axis=1)
    return list(np.all(gaps <= tolerance, axis=1) & same_side)
