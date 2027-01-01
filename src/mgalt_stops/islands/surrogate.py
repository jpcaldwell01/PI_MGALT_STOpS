"""Surrogate island: a search that asks a model first and the solver second.

A model of the solver learns from every evaluation that any island has made, see ``learning.gap_model``. It
is much faster than the solver and roughly right near the good members. Each generation

1. continues the training with the best members so far,
2. makes many candidates for every member of the population. Most combine other members, as DE does,
3. lets the model predict their costs and keeps the best candidate for each member,
4. moves some of the best members by a step that the model calculates instead: to where, according to
   the model, both arcs of every leg meet,
5. evaluates these candidates with the solver. Each replaces its member if it is really better.

Predictions only decide what to evaluate. Every cost that the island keeps, reports or shares comes from
the solver.
"""

import numpy as np

from mgalt_stops.islands.island import IslandResult, IslandRun
from mgalt_stops.islands.population import random_members
from mgalt_stops.islands.repair import repair_members
from mgalt_stops.islands.sharing import BestSolutions
from mgalt_stops.learning.archive import match_gaps
from mgalt_stops.learning.gap_model import GapModel
from mgalt_stops.problem import costs_of, evaluate_all

# Candidates
CHANGED_SHARES = (0.1, 0.3, 0.8)  # of the variables. Few for careful changes, many for bold ones
SCALE = (0.5, 0.9)  # factor on the difference of two members, as for DE
# Steps of the model
STEPS = 3  # small ones, each from where the last one ended
FIRST_REACH = 0.1  # longest step, with every variable as a share of its range
REACH = (0.002, 0.5)  # smallest and largest value it adapts to
DAMPING = 1e-3  # shortens steps in directions in which the gaps hardly change
# Training
FIRST_EPOCHS = 10  # as many times more at the start of a round
LINEAR_EXAMPLES = 1000  # best members for the last layer of the model
FEWEST_EXAMPLES = 20  # before that, the island works without the model


class _Population:
    """The members, their costs, and what the model needs to know about them."""

    def __init__(self, members, costs, leg_costs, gaps):
        self.members, self.costs, self.leg_costs, self.gaps = members, costs, leg_costs, gaps
        self.reach = np.full(len(members), FIRST_REACH)

    def replace(self, targets, members, costs, leg_costs, gaps):
        """Let each new member take the place of its target if it is better."""
        better = costs < self.costs[targets]
        places = targets[better]
        self.members[places], self.costs[places] = members[better], costs[better]
        self.leg_costs[places], self.gaps[places] = leg_costs[better], gaps[better]

    def adapt_reach(self, targets, costs):
        """Trust the model further after a step that helped much, and less far after one that failed."""
        ratio = costs / self.costs[targets]
        factor = np.select([ratio < 0.5, ratio < 1], [1.5, 1.0], 0.5)
        self.reach[targets] = np.clip(self.reach[targets] * factor, *REACH)


def run_surrogate(run: IslandRun) -> IslandResult:
    problem, options = run.problem, run.problem.mission.surrogate
    workers = problem.mission.workers if problem.mission.parallel else 1
    model = GapModel(problem, run.rng, options.hidden, workers=workers) if options.model else None
    members = run.add_shared(random_members(problem, run.rng, options.population))
    costs, leg_costs, gaps, *scores = _evaluate(run, members)
    population = _Population(members, costs, leg_costs, gaps)
    best = BestSolutions(*members.shape, problem.setup.legs)
    best.update(scores[0], members, scores[1])

    qualities, trained = [], False
    for generation in range(options.generations):
        usable = model is not None and len(problem.archive) >= FEWEST_EXAMPLES
        if usable:
            archive, count = problem.archive, options.examples
            epochs = options.epochs * (1 if trained else FIRST_EPOCHS)
            model.fit(archive.members[:count], archive.gaps[:count], epochs, LINEAR_EXAMPLES)
            trained = True
        chosen, targets, steps, predicted = propose(problem, run.rng, population, model if usable else None)
        costs, leg_costs, gaps, *scores = _evaluate(run, chosen)
        quality = rank_correlation(predicted, costs) if usable else None
        qualities.append(np.nan if quality is None else quality)
        run.report_generation(generation + 1, options.generations, costs, quality)

        population.adapt_reach(targets[:steps], costs[:steps])
        population.replace(targets, chosen, costs, leg_costs, gaps)
        best.update(scores[0], chosen, scores[1])
    result = run.finish(best)
    result.model_quality = np.array(qualities)
    return result


def _evaluate(run, members):
    """Costs, leg costs, gaps, scores and leg scores of all members from the solver, counted and remembered."""
    results = evaluate_all(run.problem, members)
    run.evaluations += len(members)
    costs, leg_costs = costs_of(results)
    scores, leg_scores = run.problem.scores(results)
    run.record(scores, leg_scores)
    run.problem.best_legs.remember(members, leg_scores)
    return costs, leg_costs, match_gaps(run.problem.setup, results), scores, leg_scores


def propose(problem, rng, population, model):
    """One candidate for each member of the population.

    Returns the candidates, the members they compete with, how many of them, from the first, are steps
    of the model, and the costs that the model predicts for them.
    """
    options, count = problem.mission.surrogate, len(population.members)
    if model is None:
        return combine_members(problem, rng, population, 1), np.arange(count), 0, None

    # What the model gets wrong about a member, it mostly gets wrong about its neighbours too
    errors = population.gaps - model.gaps(population.members)
    errors[~np.isfinite(errors)] = 0
    candidates = combine_members(problem, rng, population, options.candidates)
    parents = np.tile(np.arange(count), options.candidates)
    predicted = model.costs(candidates, model.gaps(candidates) + errors[parents] / 2)
    predicted = np.where(np.isfinite(predicted), predicted, np.inf).reshape(options.candidates, count)
    picked = np.argmin(predicted, axis=0)
    combined, predicted = candidates[picked * count + np.arange(count)], predicted.min(axis=0)

    solved = np.isfinite(population.gaps).all(axis=(1, 2))
    steps = min(int(options.step_share * count), np.count_nonzero(solved))
    if not steps:
        return combined, np.arange(count), 0, predicted
    # The best members move by a step. The rest of the evaluations go to the most promising combinations
    leaders = np.argsort(population.costs)[:steps]
    moved, moved_costs = model_steps(problem, model, population, leaders, errors[leaders])
    others = np.argsort(predicted)[: count - steps]
    return (
        np.vstack((moved, combined[others])),
        np.concatenate((leaders, others)),
        steps,
        np.concatenate((moved_costs, predicted[others])),
    )


def combine_members(problem, rng, population, tries):
    """``tries`` candidates for every member: all members in order, again and again.

    As in DE, some variables come from a point between a random member and the best one, plus the scaled
    difference of two others. Legs can come from the memory of the best legs, as on every island.
    """
    members, count = population.members, len(population.members)
    total = tries * count
    parents = members[np.tile(np.arange(count), tries)]
    bases, first, second = rng.integers(count, size=(3, total))
    base = members[bases]
    base = base + rng.random((total, 1)) * (members[np.argmin(population.costs)] - base)
    low, high = SCALE
    changed = base + (low + (high - low) * rng.random(base.shape, np.float32)) * (members[first] - members[second])
    candidates = np.where(rng.random(base.shape, np.float32) < rng.choice(CHANGED_SHARES, (total, 1)), changed, parents)

    memory, layout = problem.best_legs, problem.space.layout
    if problem.mission.best_leg_tracking:
        for leg in range(layout.legs):
            chosen = np.flatnonzero(rng.random(total) < memory.probability)
            if memory.members[leg] and len(chosen):
                genes = layout.leg_genes(leg)
                remembered = np.array(memory.members[leg])[:, genes]
                candidates[chosen, genes] = remembered[rng.integers(len(remembered), size=len(chosen))]
    return repair_members(problem, candidates)


def model_steps(problem, model, population, chosen, errors):
    """Move members to where the arcs meet according to the model. Returns them and their predicted costs.

    This is the Gauss-Newton method: the model gives the gaps g and their derivatives J by all variables x.
    There are more variables than gaps, so many changes close the gaps, and the shortest one is
    dx = -J^T (J J^T)^-1 g. The gaps are the real ones at the start, and the model only says how they change.
    """
    space, layout = problem.space, problem.space.layout
    later_departures = [layout.departure(leg) for leg in range(1, layout.legs)]  # follow from the flight times
    free = ~space.switches & (space.high > space.low)
    free[later_departures] = False
    ranges = (space.high - space.low)[free]
    flights = [layout.time_of_flight(leg) for leg in range(layout.legs)]
    reach = population.reach[chosen, None] / STEPS

    members = population.members[chosen]
    for _ in range(STEPS):
        gaps, gradients = model.gaps_and_gradients(members)
        count = len(members)
        gaps = np.hstack(((gaps + errors).reshape(count, -1), model.time_gaps(members)))
        by_time = np.zeros((count, layout.legs, layout.size))
        by_time[:, np.arange(layout.legs), flights] = model.time_slope
        gradients = np.concatenate((gradients.reshape(count, -1, layout.size), by_time), axis=1)[:, :, free] * ranges
        square = gradients @ np.swapaxes(gradients, 1, 2)
        size = np.trace(square, axis1=1, axis2=2)[:, None, None] / square.shape[1]
        square = square + (DAMPING * size + 1e-9) * np.eye(square.shape[1])
        change = -(np.swapaxes(gradients, 1, 2) @ np.linalg.solve(square, gaps[:, :, None]))[:, :, 0]
        length = np.linalg.norm(change, axis=1, keepdims=True)
        change *= np.minimum(1, reach / np.maximum(length, 1e-12))
        members[:, free] += change * ranges
        members = repair_members(problem, members)
    return members, model.costs(members, model.gaps(members) + errors)


def rank_correlation(predicted, costs):
    """Spearman's: 1 if both put the members in the same order, 0 for no relation."""
    ranks = [np.argsort(np.argsort(values)) for values in (predicted, costs)]
    if len(costs) < 2 or np.ptp(predicted) == 0 or np.ptp(costs) == 0:
        return 0.0
    return float(np.corrcoef(ranks)[0, 1])
