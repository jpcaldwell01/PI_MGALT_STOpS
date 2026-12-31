"""Indirect solver: three costates per arc steer a constant thrust."""

import numpy as np
from scipy.integrate import solve_ivp

from mgalt_stops.solvers.eom import indirect_rates
from mgalt_stops.solvers.layout import gene_layout
from mgalt_stops.solvers.result import Arc, Evaluation, IntegrationError
from mgalt_stops.solvers.setup import MU, TU, SolverSetup, force
from mgalt_stops.solvers.shooting import shoot

SAMPLES = 400  # per arc
FAILURE_COST = 9999999999999999

# Relative and absolute error tolerance of the integration. SciPy's default absolute
# tolerance (1e-6) is too loose for states of order 1: costs were off by up to 3e-4
# relative, and differed between machines.
TOLERANCE = 1e-10


def solve_indirect(setup: SolverSetup, member: np.ndarray) -> Evaluation:
    """Evaluate a member. A failed integration gives ``FAILURE_COST``, divided over the legs."""
    member = np.array(member, dtype=float)
    layout = gene_layout(False, setup.legs, setup.segments)
    try:
        return shoot(setup, layout, member, _Costates(setup, layout, member))
    except IntegrationError:
        return Evaluation(FAILURE_COST, np.full(setup.legs, FAILURE_COST / setup.legs), member)


class _Costates:
    def __init__(self, setup, layout, member):
        self.setup, self.member = setup, member
        self.half_times = [member[layout.time_of_flight(leg)] * 86400 * (1 / TU) / 2 for leg in range(setup.legs)]
        self.departure_costates, self.arrival_costates = _costate_genes(layout)
        self.first_match_mass = None

    def forward(self, leg, days, state):
        times = np.linspace(0, self.half_times[leg], SAMPLES)
        arc = self._integrate(times, self.departure_costates[leg], state)
        if leg == 0:
            self.first_match_mass = arc.end[4]
        return arc

    def arrival_mass(self, leg, forward):
        """The engine never stops, so both halves of a leg burn the same."""
        return forward.start[4] - 2 * (forward.start[4] - forward.end[4])

    def backward(self, leg, state):
        return self._integrate(np.linspace(self.half_times[leg], 0, SAMPLES), self.arrival_costates[leg], state)

    def flyby_engine(self, leg, arrival_mass):
        """Known issue: every flyby uses the mass at the first match point."""
        duty_cycle = 1.0 if self.setup.duty_cycle is None else self.setup.duty_cycle
        return 2 * self.half_times[leg], self.first_match_mass, duty_cycle

    def flight_times(self, leg):
        """Known issue: a single leg only counts half its time."""
        return (0.0 if self.setup.legs == 1 else self.half_times[leg]), self.half_times[leg]

    def _integrate(self, times, costates, state):
        setup = self.setup
        try:
            solution = solve_ivp(
                indirect_rates,
                (times[0], times[-1]),
                [*self.member[costates], *state],
                t_eval=times,
                args=(MU, force(setup.thrust), setup.mass_flow * TU),
                rtol=TOLERANCE,
                atol=TOLERANCE,
            )
        except (ArithmeticError, ValueError) as error:  # ValueError: solve_ivp got a start state that is not finite
            raise IntegrationError(str(error)) from error
        if not solution.success:
            raise IntegrationError(solution.message)
        return Arc(times, solution.y.T)


def _costate_genes(layout):
    """Indices of the departure and the arrival costates of each leg.

    Known issues, which the reference values contain: a single leg takes its arrival
    costates from genes 4, 3, 2, and legs between two flybys take the departure costates of
    the last leg and the arrival costates of the first.
    """
    first = [layout.departure(leg) + 1 for leg in range(layout.legs)]
    departure = [[i, i + 1, i + 2] for i in first]
    arrival = [[i + 3, i + 4, i + 5] for i in first]
    if layout.legs == 1:
        arrival = [[4, 3, 2]]
    for leg in range(1, layout.legs - 1):
        departure[leg], arrival[leg] = departure[-1], arrival[0]
    return departure, arrival
