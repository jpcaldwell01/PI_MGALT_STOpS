"""Monotonic basin hopping island.

A global search evaluates many random members. If the arcs of a member meet closely enough it is feasible, and the
basin around it is explored by small random changes. A local search then repeats this with new members around the best
basins. With forward shooting, a member is feasible if the trajectory passes through the sphere of influence of its
target.

Section 3.4 of the thesis, which brought it to STOpS with Malloy's version, after J. Englander, B. Conway and T.
Williams. Without a feasible member this is only a random search.
"""

import numpy as np

from mgalt_stops.ephemeris.constants import AU
from mgalt_stops.islands.island import IslandResult, IslandRun
from mgalt_stops.islands.population import put_best_legs, random_members
from mgalt_stops.islands.random import random_float
from mgalt_stops.islands.repair import repair_dates
from mgalt_stops.islands.sharing import BestSolutions
from mgalt_stops.numerics.threads import map_threads
from mgalt_stops.problem import evaluate, evaluate_all
from mgalt_stops.solvers.cost import angle_gap
from mgalt_stops.solvers.encounter import enters_sphere
from mgalt_stops.solvers.evaluation import with_trajectory
from mgalt_stops.solvers.setup import FORWARD_ONLY, SEGMENTED

KEEP = 100  # best members of a search that are checked for feasibility
CHUNK = 100  # members evaluated between two progress reports
PATH_POINTS = 400  # of a trajectory, to see whether it passes its target


def run_mbh(run: IslandRun) -> IslandResult:
    """One turn of the island."""
    problem, options = run.problem, run.problem.mission.mbh
    members = random_members(problem, run.rng, options.global_members)
    members = run.add_shared(put_best_legs(problem, run.rng, members))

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
        leg_costs = np.vstack((leg_costs, local_leg_costs))

    run.best_costs, run.mean_costs = [min(costs)], [np.mean(costs)]
    best = BestSolutions(*members.shape, problem.setup.legs)
    best.update(costs, members, leg_costs)
    return run.finish(best)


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
        scores, _ = problem.scores(results[step * CHUNK :])
        run.keep_best(scores, chunk)
        run.report(f"{name} search", step + 1, steps, scores)

    costs, leg_costs = problem.scores(results)
    kept = np.sort(np.argsort(costs)[:KEEP])
    costs, leg_costs, members = costs[kept], leg_costs[kept], members[kept]
    results = [results[i] for i in kept]
    tolerance = search_tolerance(run, results)
    feasible = np.array([_is_feasible(problem, result, tolerance) for result in results])

    starts = np.flatnonzero(feasible)
    spread = options.perturbation_percent[run.migration] / loop
    # Every basin has its own random numbers, so serial and parallel runs give the same result
    basin_arguments = [
        (problem, rng, costs[i], members[i], leg_costs[i], tries, tolerance, spread)
        for i, rng in zip(starts, run.rng.spawn(len(starts)), strict=True)
    ]
    workers = problem.mission.workers if problem.mission.parallel else 1
    basins = map_threads(lambda arguments: explore_basin(*arguments), basin_arguments, workers)
    for step, (i, basin) in enumerate(zip(starts, basins, strict=True)):
        costs[i], members[i], leg_costs[i], evaluations = basin
        run.evaluations += evaluations
        run.keep_best(costs[i : i + 1], members[i : i + 1])
        run.report(f"{name} basins", step + 1, len(starts), costs[starts[: step + 1]])
    return costs, members, leg_costs, feasible


def search_tolerance(run, results):
    """How closely arcs have to meet in this migration, see ``feasible_legs``. The same for all ``results``."""
    options = run.problem.mission.mbh
    percent = options.feasibility_percent[run.migration]
    return percent if run.problem.mission.solver in FORWARD_ONLY else options.feasibility_tolerance * percent


def explore_basin(problem, rng, cost, member, leg_costs, tries, tolerance, spread):
    """Change a member at random and move on whenever the result is feasible and better.

    Each success halves the tolerance and the size of the changes. Ends after ``tries``
    failures in a row. Returns the cost, member, leg costs and number of evaluations.
    """
    failures = evaluations = 0
    while failures < tries:
        evaluations += 1
        result = evaluate(problem, perturb(problem, rng, member, spread))
        (new_cost,), (new_leg_costs,) = problem.scores([result])
        if new_cost < cost and _is_feasible(problem, result, tolerance):
            cost, member, leg_costs = new_cost, result.member, new_leg_costs
            failures = 0
            tolerance, spread = tolerance / 2, spread / 2
        else:
            failures += 1
    return cost, member, leg_costs, evaluations


def perturb(problem, rng, member, percent):
    """Change every variable by up to ``percent`` of its value, and departure dates by up to
    ``percent`` of their window. Flip switches with a probability of ``percent``."""
    space, layout = problem.space, problem.space.layout
    change = member * percent
    for gene in (layout.departure(leg) for leg in range(layout.legs)):
        change[gene] = (space.high[gene] - space.low[gene]) * percent
    changed = random_float(rng, member - change, member + change, len(member))
    switches = np.flatnonzero(space.switches)
    flipped = switches[rng.random(len(switches)) < percent]
    changed[switches] = member[switches]
    changed[flipped] = 1 - member[flipped]
    return repair_dates(problem, np.clip(changed, space.low, space.high))


def _is_feasible(problem, result, tolerance):
    """Whether one leg is feasible, or every one if the options say so."""
    legs = feasible_legs(problem, result, tolerance)
    return all(legs) if problem.mission.mbh.all_legs_feasible else any(legs)


def feasible_legs(problem, result, tolerance):
    """For each leg, whether both arcs meet within ``tolerance`` [DU, DU/TU] at the match point.

    The tolerance holds for each part of the gap: the distances away from the Sun and along the orbit,
    which is the angle between both ends times the radius, and the radial and tangential velocities.
    With forward shooting, whether the trajectory enters the target's sphere of influence, made larger
    by the share ``tolerance``. No leg is feasible if a date lies outside the limits or the integration failed.
    """
    layout, (low, high) = problem.space.layout, problem.space.limits
    if result.dates is None:
        return [False] * layout.legs
    for leg, (departure, arrival) in enumerate(result.dates):
        start, days = layout.departure(leg), layout.time_of_flight(leg)
        in_window = low[start] <= departure <= high[start]
        if not (in_window and low[start] + low[days] <= arrival <= high[start] + high[days]):
            return [False] * layout.legs
    if problem.mission.solver in FORWARD_ONLY:
        radius = problem.setup.soi_radius[1] / AU * (1 + tolerance)
        solver, setup = problem.mission.solver, problem.setup
        samples = max(2, PATH_POINTS // setup.segments) if solver in SEGMENTED else PATH_POINTS
        flight = with_trajectory(solver, setup, result, samples).legs[0].forward
        return [enters_sphere(flight.states[:, -5:], result.backward_end[0], radius)]
    gaps = (result.forward_end - result.backward_end)[:, :4]
    gaps[:, 1] = result.forward_end[:, 0] * np.radians(angle_gap(gaps[:, 1]))
    return list(np.all(np.abs(gaps) <= tolerance, axis=1))
