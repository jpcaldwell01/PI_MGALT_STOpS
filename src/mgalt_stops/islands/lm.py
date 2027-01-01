"""Levenberg-Marquardt island: many local searches side by side, which follow the derivatives of the gaps.

The cost of a member is a sum of squares: the gaps between both arcs at each match point, in tolerances, and the
difference from the wanted flight times. The other islands only see the sum. This one sees every gap with its
sign, measures how each changes with each variable, and steps to where they all vanish if the changes go on like
that. Where the steps are too long for this, the damping makes them shorter and turns them downhill.

The steps and the control of the damping are algorithm 3.16 of K. Madsen, H. B. Nielsen and O. Tingleff, Methods
for Non-Linear Least Squares Problems, 2nd edition, Technical University of Denmark (2004). Three things differ:

- Variables count as shares of their range. One that would leave its limits stops there, and the others make up for
  it. Thrust angles that may have any value turn on past 360 deg instead.
- There are more variables than gaps, so the equations are solved for the gaps, see ``bounded_step``.
- The derivatives come from finite differences, and one evaluation serves many variables, see ``probe_groups``.

A descent ends when its member is good enough or hardly gets better. Mostly the gaps are not closed then: it has
found a local minimum. So the search hops away by a small random change and descends again, always from its best
member so far. This is monotonic basin hopping with a local solver. C. H. Yam, D. Di Lorenzo and D. Izzo used it for
low-thrust trajectories in 2011, as B. M. Burhani et al. report (arXiv 2305.18368). The changes have a Cauchy
distribution, mostly small and sometimes large. J. A. and A. C. Englander compared distributions for such
trajectories in 2014. Pareto was the most robust, which they put down to its heavy tail, as R. Beeson et al. report
(arXiv 2412.20023). Cauchy has one too.

After some hops without success, or with a member that is good enough, a new search starts from the best of a few
random members. In the first step of a round, members from other islands compete for the starts too. Switches only
differ between searches.
"""

import numpy as np

from mgalt_stops.ephemeris.constants import AU
from mgalt_stops.islands.island import IslandResult, IslandRun
from mgalt_stops.islands.population import put_best_legs, random_members
from mgalt_stops.islands.repair import repair_members
from mgalt_stops.islands.sharing import BestSolutions
from mgalt_stops.problem import costs_of, evaluate_all
from mgalt_stops.solvers.cost import flight_time_slope, scaled_gaps
from mgalt_stops.solvers.setup import FORWARD_ONLY, INDIRECT, LT_INDIRECT, SEGMENTED

KEEP = 100  # best members, for the other islands and the result
# Changes of the variables that measure the derivatives
PROBE = 1e-6  # share of the range
# For dates: the distance of two samples in the planet tables. Between them the velocity of a planet jumps a little,
# because of its moons. Shorter probes often miss the jump, or see it as a steep slope.
PROBE_DAYS = 0.25
IN_THE_CIRCLE = 1 - 1e-9  # longest controls of a flyby. The solver shrinks those on the wrong side by a jump
LEAST_DAMPING = 1e-12
STEERED_BY_COSTATES = (INDIRECT, LT_INDIRECT)
# Of the first two costates together, before all three are made smaller to fit between their limits of -1 and 1
COSTATE_SIZES = 0.2, 0.7
SMALLEST_TANGENTIAL = 0.05  # costate, which the third one is divided by
TRIES = 10  # to find the variables that stop at their limits


def run_lm(run: IslandRun) -> IslandResult:
    """One turn of the island."""
    return run_searches(Searches(run, run.problem.mission.lm))


def run_searches(searches: "Searches") -> IslandResult:
    """One turn of any island that is made of ``Searches``."""
    run, options = searches.run, searches.options
    for step in range(options.steps):
        searches.step()
        run.report_generation(step + 1, options.steps, searches.costs, searches.model_quality)
    searches.close(np.arange(options.searches))
    return run.finish(searches.best)


class Searches:
    """The member of every search, and what is known about the place where it is.

    Other islands use the same searches with starts of their own: they replace ``candidates``.
    """

    model_quality = None  # for the progress reports of islands with a model

    def __init__(self, run, options):
        problem = run.problem
        self.run, self.problem, self.options = run, problem, options
        space, layout = problem.space, problem.space.layout
        low, high = space.limits
        self.free = ~space.switches & (high > low)
        self.free[[layout.departure(leg) for leg in range(1, layout.legs)]] = False  # follow from the flight times
        self.low, self.range = low[self.free], (high - low)[self.free]
        self.turns = (find_angles(problem) & (high - low == 360))[self.free]
        self.probes = Probes(problem, low, high, self.free)
        self.best = BestSolutions(KEEP, layout.size, layout.legs)

        count = options.searches
        self.members, self.costs = np.zeros((count, layout.size)), np.zeros(count)
        self.starts = np.zeros((count, layout.size))  # of the present descents
        self.scores, self.leg_scores = np.zeros(count), np.zeros((count, layout.legs))  # for the other islands
        self.ends = np.zeros((count, layout.legs, 2, 4))
        self.gaps = self.slopes = None  # slopes: derivatives of the gaps (searches, gaps, free variables)
        self.damping, self.growth = np.zeros(count), np.zeros(count)
        self.steps, self.stalled = np.zeros(count, int), np.zeros(count, int)
        # Where each search hops from, and how often that has failed
        self.homes, self.home_costs = np.zeros((count, layout.size)), np.full(count, np.inf)
        self.home_scores, self.home_leg_scores = np.zeros(count), np.zeros((count, layout.legs))
        self.failures = np.zeros(count, int)
        self._start(np.arange(count), run.add_shared(self.candidates(count)))

    def candidates(self, searches):
        """``options.candidates`` members for each new search."""
        return random_candidates(self.problem, self.run.rng, searches * self.options.candidates, self.options.turn_rate)

    def step(self):
        """Move every search once, then let those hop or start anew whose descent is over."""
        options = self.options
        values = (self.members[:, self.free] - self.low) / self.range
        change, predicted = bounded_step(values, self.gaps, self.slopes, self.damping, self.turns)
        members = self.members.copy()
        values += change
        values[:, self.turns] %= 1
        members[:, self.free] = self.low + values * self.range
        members, costs, scores, leg_scores, ends = self._evaluate(members)

        gain = self.costs - costs
        better = gain > 0
        with np.errstate(over="ignore"):  # a gain that is far too large counts as 1, and a loss as 0
            quality = np.minimum(1, gain / np.maximum(predicted, 1e-300))  # of the prediction
        self.damping *= np.where(better, np.maximum(1 / 3, 1 - (2 * np.maximum(quality, 0) - 1) ** 3), self.growth)
        self.damping = np.clip(self.damping, LEAST_DAMPING, 1e300)
        self.growth = np.where(better, 2, 2 * self.growth)
        self.stalled = np.where(gain > options.least_progress * self.costs, 0, self.stalled + 1)
        self.steps += 1
        for kept, new in (
            (self.members, members),
            (self.costs, costs),
            (self.scores, scores),
            (self.leg_scores, leg_scores),
            (self.ends, ends),
        ):
            kept[better] = new[better]

        done = (self.stalled >= options.patience) | (self.steps >= options.longest) | (self.costs < options.good_enough)
        self._measure(np.flatnonzero(better & ~done))
        if done.any():
            self._go_on(np.flatnonzero(done))

    def _go_on(self, places):
        """Keep what the descents of some searches have found, then hop or start anew."""
        options = self.options
        if self.problem.experience is not None:
            self.problem.experience.add(self.starts[places], self.members[places], self.costs[places])
        better = self.costs[places] < (1 - options.least_progress) * self.home_costs[places]
        improved = places[better]
        self.failures[places] += 1
        self.failures[improved] = 0
        self._settle(improved)
        is_over = (self.failures[places] >= options.hops) | (self.home_costs[places] < options.good_enough)
        over, rest = places[is_over], places[~is_over]
        if len(rest):
            self._start(rest, self._hop(self.homes[rest]))
        if len(over):
            self.close(over)
            self._start(over, self.candidates(len(over)))

    def _settle(self, places):
        """Make the members of some searches the ones to hop from."""
        self.homes[places], self.home_costs[places] = self.members[places], self.costs[places]
        self.home_scores[places], self.home_leg_scores[places] = self.scores[places], self.leg_scores[places]

    def _hop(self, homes):
        """Change every variable at random, and mirror those that leave their limits."""
        size = (len(homes), len(self.low))
        values = (homes[:, self.free] - self.low) / self.range
        values += np.clip(self.options.hop_size * self.run.rng.standard_cauchy(size), -1, 1)
        members = homes.copy()
        members[:, self.free] = self.low + (1 - np.abs(1 - np.abs(values))) * self.range
        return members

    def close(self, places):
        """Keep the results of searches, and forget where they were."""
        self._settle(places[self.costs[places] < self.home_costs[places]])
        found = self.home_scores[places], self.homes[places], self.home_leg_scores[places]
        self.best.update(*found)
        self.problem.best_legs.remember(found[1], found[2])
        self.home_costs[places], self.failures[places] = np.inf, 0

    def _start(self, places, candidates):
        """Begin a new search in each place, from the best of every ``len(places)``-th candidate."""
        found = self._evaluate(candidates)
        picked = np.argmin(found[1].reshape(-1, len(places)), axis=0) * len(places) + np.arange(len(places))
        kept_by_search = self.members, self.costs, self.scores, self.leg_scores, self.ends
        for kept, new in zip(kept_by_search, found, strict=True):
            kept[places] = new[picked]
        self.starts[places] = self.members[places]
        self.growth[places], self.steps[places], self.stalled[places] = 2, 0, 0
        self._measure(places)
        self.damping[places] = self.options.damping * np.max(np.sum(self.slopes[places] ** 2, axis=2), axis=1)

    def _evaluate(self, members):
        """Members as the solver used them, costs, scores, leg scores and both ends of each leg at the match point."""
        members = repair_members(self.problem, members)
        layout = self.problem.space.layout
        for leg in range(layout.legs - 1):
            controls = members[:, layout.controls(leg)]
            length = np.linalg.norm(controls, axis=1, keepdims=True)
            members[:, layout.controls(leg)] = np.where(length > IN_THE_CIRCLE, controls * IN_THE_CIRCLE, controls)
        results = evaluate_all(self.problem, members)
        self.run.evaluations += len(members)
        costs, _ = costs_of(results)
        scores, leg_scores = self.problem.scores(results)
        self.run.record(scores, leg_scores)
        self.run.keep_best(scores, members)
        return members, costs, scores, leg_scores, match_ends(results, layout.legs)

    def _measure(self, places):
        """Gaps and their derivatives for the members of some searches."""
        problem, members = self.problem, self.members[places]
        setup, flights = problem.setup, problem.setup.genes.time_of_flight
        gaps = scaled_gaps(setup, self.ends[places, :, 0] - self.ends[places, :, 1]).reshape(
            len(places), 4 * setup.legs
        )
        slopes, evaluations = self.probes.slopes(members, self.ends[places])
        self.run.evaluations += evaluations
        if setup.time_weight:
            slope = flight_time_slope(setup)
            gaps = np.hstack((gaps, (members[:, flights] - setup.times_of_flight) * slope))
            by_flight = np.zeros((len(places), setup.legs, members.shape[1]))
            by_flight[:, np.arange(setup.legs), flights] = slope
            slopes = np.concatenate((slopes, by_flight), axis=1)
        slopes = slopes[:, :, self.free] * self.range
        # Without numbers to work with, a search stays where it is until it is replaced
        solved = np.isfinite(gaps).all(axis=1)
        gaps[~solved], slopes[~solved] = 0, 0
        if self.gaps is None:
            self.gaps, self.slopes = gaps, slopes
        else:
            self.gaps[places], self.slopes[places] = gaps, slopes


def find_angles(problem):
    """Which variables are thrust angles (variables,)."""
    layout = problem.space.layout
    angles = np.zeros(layout.size, dtype=bool)
    if problem.mission.solver in SEGMENTED:
        for leg in range(layout.legs):
            angles[layout.steering_genes(leg)] = np.arange(layout.steering) % 2 == 1
    return angles


def random_candidates(problem, rng, count, turn_rate):
    """Random members, some with remembered legs."""
    members = random_members(problem, rng, count)
    if turn_rate is not None and problem.mission.solver in STEERED_BY_COSTATES:
        aim_costates(problem, rng, members, turn_rate)
    return put_best_legs(problem, rng, members)


def aim_costates(problem, rng, members, turn_rate):
    """Give the arcs of ``members`` thrust in a random direction, which turns slowly.

    It turns by up to ``turn_rate`` times the angle that the planet of the arc moves in the same time.

    Costates drawn one by one mostly mean thrust that turns fast and so cancels itself. This draws the angle of the
    thrust and how fast it turns, and derives the costates from them: the adjoint control transformation of L. C. W.
    Dixon and M. C. Biggs (1972), as J. Graebner and R. Beeson describe it (arXiv 2501.07005). The third costate
    follows from the equations of motion, with the planet of the arc on a circle at its first distance.
    """
    layout, low, high = problem.space.layout, *problem.space.limits
    count, planets = len(members), problem.setup.ephemeris.positions[:, 0].reshape(-1, 3)
    for leg in range(layout.legs):
        first = layout.steering_genes(leg).start
        for arc in range(layout.steering // 3):
            genes = slice(first + 3 * arc, first + 3 * arc + 3)
            turning = (np.linalg.norm(planets[leg + arc]) / AU) ** -1.5  # of the planet [rad/TU]
            size, angle = rng.uniform(*COSTATE_SIZES, count), rng.uniform(-np.pi, np.pi, count)
            rate = rng.uniform(-turn_rate, turn_rate, count) * turning
            radial, tangential = -size * np.sin(angle), -size * np.cos(angle)
            tangential = np.copysign(np.maximum(np.abs(tangential), SMALLEST_TANGENTIAL), tangential)
            squares = radial**2 + tangential**2
            third = turning * tangential - (rate * squares - 2 * turning * radial**2) / tangential
            costates = np.stack((radial, tangential, third), axis=1)
            costates /= np.maximum(1, np.abs(third))[:, None]  # only their ratios matter
            members[:, genes] = np.clip(costates, low[genes], high[genes])


def match_ends(evaluations, legs):
    """States of both arcs at the match points, without the mass (members, legs, 2, 4). nan for failed integrations."""
    ends = np.full((len(evaluations), legs, 2, 4), np.nan)
    for i, evaluation in enumerate(evaluations):
        if evaluation.dates is not None:
            ends[i, :, 0], ends[i, :, 1] = evaluation.forward_end[:, :4], evaluation.backward_end[:, :4]
    return ends


@np.errstate(over="ignore")  # the slopes next to failed integrations can be too large. See ``_solve``
def bounded_step(values, gaps, slopes, damping, unlimited=False):
    """The step of every search, and by how much it lowers the cost if the gaps are as linear as the slopes say.

    ``values`` (searches, variables) lie between 0 and 1, and so do they after the step, except for those that
    ``unlimited`` (variables,) marks. ``gaps`` are (searches, gaps) and ``slopes`` (searches, gaps, variables).
    The step dx lowers |g + J dx|^2 + damping * |dx|^2. It is the usual -(J^T J + damping)^-1 J^T g, in the form
    -J^T (J J^T + damping)^-1 g that has one equation for each gap.
    """
    unlimited = np.asarray(unlimited)
    change, stopped = np.zeros_like(values), np.zeros(values.shape, dtype=bool)
    diagonal = damping[:, None, None] * np.eye(gaps.shape[1]) + 1e-30 * np.eye(gaps.shape[1])
    for _ in range(TRIES):
        moving = np.where(stopped[:, None], 0, slopes)
        rest = gaps + _times(slopes, np.where(stopped, change, 0))
        weights = _solve(moving @ np.swapaxes(moving, 1, 2) + diagonal, rest[:, :, None])
        change = np.where(stopped, change, -(np.swapaxes(moving, 1, 2) @ weights)[:, :, 0])
        beyond = ~stopped & ~unlimited & ((values + change < 0) | (values + change > 1))
        if not beyond.any():
            break
        change = np.where(beyond, np.clip(values + change, 0, 1) - values, change)
        stopped |= beyond
    change = np.where(unlimited, change, np.clip(values + change, 0, 1) - values)
    return change, np.sum(gaps**2, axis=1) - np.sum((gaps + _times(slopes, change)) ** 2, axis=1)


def _solve(matrices, right):
    """Solve a set of symmetric systems.

    Some have no unique solution if gaps depend on each other and nothing damps, and failed integrations can make the
    numbers too large. The first get their shortest solution, and the others none: 0.
    """
    try:
        solutions = np.linalg.solve(matrices, right)
    except np.linalg.LinAlgError:  # raised for all systems if one is singular
        solutions = np.linalg.pinv(np.nan_to_num(matrices), hermitian=True) @ right
    return np.where(np.isfinite(solutions), solutions, 0)


def _times(matrices, vectors):
    """Product of each matrix with its vector."""
    return (matrices @ vectors[:, :, None])[:, :, 0]


def probe_groups(layout, forward_only, free):
    """Variables that can be changed in the same evaluation, as lists of (variable, arcs it moves).

    Dates and flight times move all arcs: None. The steering of an arc only moves that arc, (leg, 0) for the forward
    and (leg, 1) for the backward one. The solvers return both ends at the match point, so one evaluation shows the
    effect of one variable of every arc. The controls of a flyby move the arcs before and after it, and its
    periapsis the one after it. This holds as long as the steering does not change the mass. If the mass flow
    follows the thrust or the distance from the Sun it does, and some derivatives are off by up to a quarter. Searches
    still end as low as with one variable at a time and the same number of evaluations.
    """
    groups = [[(0, None)], *([(layout.time_of_flight(leg), None)] for leg in range(layout.legs))]
    legs, flybys = range(layout.legs), range(layout.legs - 1)
    first = [layout.steering_genes(leg).start for leg in legs]
    if forward_only:
        groups += [[(first[0] + i, None)] for i in range(layout.steering)]
    else:
        half = layout.steering // 2
        groups += [
            [(first[leg] + side * half + i, ((leg, side),)) for leg in legs for side in (0, 1)] for i in range(half)
        ]
        groups.append([(layout.periapsis(leg), ((leg + 1, 0),)) for leg in flybys])
        groups += [[(layout.controls(leg).start + i, ((leg, 1), (leg + 1, 0))) for leg in flybys] for i in (0, 1)]
    groups = [[(gene, arcs) for gene, arcs in group if free[gene]] for group in groups]
    return [group for group in groups if group]


class Probes:
    """Derivatives of the gaps by finite differences."""

    def __init__(self, problem, low, high, free):
        layout = problem.space.layout
        self.problem = problem
        self.groups = probe_groups(layout, problem.mission.solver in FORWARD_ONLY, free)
        self.changed = np.array([(i, gene) for i, group in enumerate(self.groups) for gene, _ in group], dtype=int)
        self.changed = self.changed.reshape(-1, 2).T  # numbers of the groups, and of their variables
        self.sizes = PROBE * (high - low)
        self.sizes[[0, *problem.setup.genes.time_of_flight]] = PROBE_DAYS
        self.turning = high.copy()  # above this a variable is probed downwards
        for leg in range(layout.legs - 1):
            self.turning[layout.controls(leg)] = 0  # towards the middle of the circle
        self.turning -= self.sizes

    def members(self, members):
        """Every member with one group changed at a time (members * groups, genes), and the changes (members, genes)."""
        count, tries, genes = len(members), len(self.groups), self.problem.setup.genes
        changes = np.where(members > self.turning, -self.sizes, self.sizes)
        probes = np.repeat(members[:, None], tries, axis=1)
        probes[:, *self.changed] += changes[:, self.changed[1]]
        probes = probes.reshape(count * tries, members.shape[1])
        probes[:, genes.departure[1:]] = probes[:, :1] + np.cumsum(probes[:, genes.time_of_flight][:, :-1], axis=1)
        return probes, changes

    def slopes(self, members, ends):
        """Derivatives of the scaled gaps (members, 4 * legs, genes), and the number of evaluations."""
        problem, layout = self.problem, self.problem.space.layout
        count, tries = len(members), len(self.groups)
        probes, changes = self.members(members)

        results = evaluate_all(problem, probes)
        moved = match_ends(results, layout.legs).reshape(count, tries, layout.legs, 2, 4) - ends[:, None]
        moved = np.nan_to_num(scaled_gaps(problem.setup, moved))
        moved[:, :, :, 1] *= -1  # the gap is the forward end minus the backward one
        slopes = np.zeros((count, layout.legs, 4, layout.size))
        for i, group in enumerate(self.groups):
            for gene, arcs in group:
                if arcs is None:
                    slopes[:, :, :, gene] = moved[:, i, :, 0] + moved[:, i, :, 1]
                else:
                    for leg, side in arcs:
                        slopes[:, leg, :, gene] += moved[:, i, leg, side]
        changes[changes == 0] = 1  # of variables that are fixed, and have slopes of zero
        return slopes.reshape(count, 4 * layout.legs, layout.size) / changes[:, None], len(probes)
