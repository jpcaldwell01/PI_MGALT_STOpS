"""The islands of the package on any function of several variables, without a mission.

An island only needs four things from a mission: the limits of the variables, its options, planet data that
covers the dates, and a solver that turns members into costs. The package finds the solver by its name in a
table. Here a solver that calls the function is added to that table, in this process only. The rest stands in
for a mission with a single leg: its first variable would be the departure date and its last one the time of
flight, and the planet data covers every date, so they are changed like any other variable.

What stays as in a mission, because it is part of the algorithms:

- GA mates numbers with 3 decimals.
- MBH changes a variable by up to a share of its value, but the departure date by a share of its window. So
  the steps are small near 0, and larger for the first variable.
- MBH only explores basins of feasible members. A function has no match point, so every member is feasible.
- An island that has done its generations stops. ``search`` then starts it again, until the budget is spent.

The LM, surrogate and generative islands cannot be used. LM follows the derivatives of the gaps at the match points,
which a function does not have, and the other two only choose where LM searches start.
"""

from types import SimpleNamespace

import numpy as np

from mgalt_stops.islands.best_legs import BestLegs
from mgalt_stops.islands.island import IslandRun
from mgalt_stops.islands.sharing import empty_offers
from mgalt_stops.optimizer import ALGORITHMS
from mgalt_stops.options import DEOptions, GAOptions, IslandOptions, MBHOptions, PSOOptions
from mgalt_stops.problem import Problem
from mgalt_stops.search_space import SearchSpace
from mgalt_stops.solvers.evaluation import SOLVERS
from mgalt_stops.solvers.layout import GeneLayout

SOLVER = "plain function"
ISLANDS = ("GA", "DE", "PSO", "MBH")
ANY_DATE = np.array([-1e9, 1e9])
MIGRATIONS = 3  # rounds after the first one, if several islands work together


class BudgetSpent(Exception):
    """Ends a search in the middle of whatever it is doing."""


class Counted:
    """A function that counts its calls, remembers the lowest value, and stops the search after ``budget`` calls.

    ``history`` holds the lowest value after each number of calls in ``checkpoints``.
    """

    def __init__(self, function, budget, checkpoints=()):
        self.function, self.budget = function, budget
        self.checkpoints, self.history = set(checkpoints), {}
        self.calls, self.lowest, self.place = 0, np.inf, None

    def __call__(self, x):
        if self.calls == self.budget:
            raise BudgetSpent
        value = float(self.function(x))
        self.calls += 1
        if value < self.lowest:
            self.lowest, self.place = value, np.array(x)
        if self.calls in self.checkpoints:
            self.history[self.calls] = self.lowest
        return value


def _solve(setup, members, states, leg_costs, solved):
    """Takes the place of a solver of the package. Both arcs of every member meet, at the same point."""
    states[:] = 0
    solved[:] = True
    for i, member in enumerate(members):
        leg_costs[i] = setup.function(member)


SOLVERS[SOLVER] = _solve


def plain_problem(function, low, high, islands, budget, pso):
    """What the package makes of a mission, for a function with limits. ``budget`` sets the generations."""
    layout = GeneLayout(1, len(low) - 2)
    space = SearchSpace(
        layout,
        np.array(low, float),
        np.array(high, float),
        np.array(low, float),
        np.array(high, float),
        np.zeros(len(low), bool),
    )
    setup = SimpleNamespace(legs=1, genes=layout.table(), ephemeris=SimpleNamespace(jd=ANY_DATE), function=function)
    mission = SimpleNamespace(
        solver=SOLVER,
        parallel=False,
        workers=1,
        best_leg_tracking=False,
        cluster_pruning=False,
        islands=islands,
        **island_options(budget // len(islands.algorithms) // (islands.migrations + 1), pso),
    )
    return Problem(mission, setup, space, BestLegs(1))


def island_options(budget, pso):
    """Those of the presets for short missions, with as many generations as the budget allows.

    MBH has no generations. Its numbers of members and tries keep the shares they have in the presets, so that
    it spends about the budget. How much that is depends on how often it succeeds.
    """
    return {
        "ga": GAOptions(75, max(1, budget // 75), tournament_size=10),
        "de": DEOptions(75, max(1, budget // 75 - 1), tournament_size=3),
        "pso": PSOOptions(50, max(1, budget // 50), informants=5, **pso),
        "mbh": MBHOptions(
            global_members=max(10, budget // 10),
            global_tries=max(5, budget // 500),
            local_members=max(5, budget // 100),
            local_tries=max(5, budget // 500),
            feasibility_percent=(75.0, 10.0, 2.2, 1.3),
            perturbation_percent=(0.13, 0.09, 0.06, 0.03),
        ),
    }


def search(function, low, high, algorithms, budget, rng, pso=None):
    """Spend ``budget`` calls of ``function``, a ``Counted``, on one island or several that share solutions.

    ``pso`` are options of PSO that differ from the default.
    """
    options = IslandOptions(MIGRATIONS if len(algorithms) > 1 else 0, algorithms=list(algorithms))
    try:
        while True:  # an island that is done starts again
            _run_islands(plain_problem(function, low, high, options, budget, pso or {}), rng)
    except BudgetSpent:
        return function


def _run_islands(problem, rng):
    """The loop of ``optimizer.optimize``, which only takes a mission."""
    options = problem.mission.islands
    offers = empty_offers(options)
    for migration in range(options.migrations + 1):
        for island, name in enumerate(options.algorithms):
            ALGORITHMS[name](IslandRun(problem, rng, offers, migration, island, lambda progress: None))
