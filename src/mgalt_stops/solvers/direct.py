"""Direct solver: thrust and thrust angle are constant in each segment of a leg."""

import math

import numpy as np
from scipy.integrate import odeint

from mgalt_stops.solvers.eom import direct_rates
from mgalt_stops.solvers.layout import gene_layout
from mgalt_stops.solvers.result import Evaluation, IntegrationError, SegmentedArc
from mgalt_stops.solvers.setup import MU, TU, SolverSetup, force
from mgalt_stops.solvers.shooting import shoot

SAMPLES = 400  # per segment
TOLERANCE = 1e-8  # relative


def solve_direct(setup: SolverSetup, member: np.ndarray) -> Evaluation:
    """Evaluate a member.

    Known issue: raises IntegrationError when the mass is not a number, which ends the run.
    """
    member = np.array(member, dtype=float)
    layout = gene_layout(True, setup.legs, setup.segments)
    return shoot(setup, layout, member, _Segments(setup, layout, member))


class _Segments:
    def __init__(self, setup, layout, member):
        self.setup = setup
        self.half = setup.segments // 2
        genes = np.array([member[layout.steering_genes(leg)] for leg in range(setup.legs)])
        self.thrust, self.angle = genes[:, 0::2], genes[:, 1::2]
        self.forward_times, self.backward_times = [], []

    def forward(self, leg, days, state):
        step = days * 86400 / self.setup.segments
        times = _segment_times(0, step, self.half)
        self.forward_times.append(times)
        self.backward_times.append(_segment_times(times[-1, -1] * TU, -step, self.half))
        return self._integrate(times, self.thrust[leg, : self.half], self.angle[leg, : self.half], state)

    def arrival_mass(self, leg, forward):
        """Mass after the second half of the leg."""
        thrust = self._backward_thrust(leg)
        if 0 < leg == self.setup.legs - 1:
            # Known issue: the last leg uses the switch of the first segment after the match point for all.
            thrust = np.full(self.half, thrust[-1])
        mass = forward.end[4]
        for times, gene in zip(self.backward_times[leg], thrust, strict=True):
            _, mass_flow = self._engine(gene)
            mass = odeint(_mass_rate, mass, times, args=(mass_flow,), rtol=TOLERANCE)[-1, 0]
        return mass

    def backward(self, leg, state):
        return self._integrate(
            self.backward_times[leg], self._backward_thrust(leg), self.angle[leg, self.half :][::-1], state
        )

    def flyby_engine(self, leg, arrival_mass):
        if self.setup.duty_cycle is not None:
            duty_cycle = self.setup.duty_cycle
        else:
            duty_cycle = 1 if self.setup.variable_thrust else np.mean(self.thrust[leg])
        return 2 * self.forward_times[leg][-1, -1], arrival_mass, duty_cycle

    def flight_times(self, leg):
        """Known issue: the backward time is 0, and legs between two flybys report the first leg's time."""
        between_flybys = 0 < leg < self.setup.legs - 1
        return self.forward_times[0 if between_flybys else leg][-1, -1], self.backward_times[leg][-1, -1]

    def _backward_thrust(self, leg):
        return self.thrust[leg, self.half :][::-1]

    def _engine(self, gene):
        """Thrust [kg DU/TU^2] and mass flow [kg/TU] of a segment."""
        newton = gene if self.setup.variable_thrust else self.setup.thrust * bool(gene)
        return force(newton), self.setup.mass_flow * TU if newton else 0.0

    def _integrate(self, times, thrust, angle, state):
        states, starts = [], []
        for segment, gene, phi in zip(times, thrust, angle, strict=True):
            starts.append(state)
            engine, mass_flow = self._engine(gene)
            phi = math.radians(phi)
            states.append(
                odeint(
                    direct_rates,
                    state,
                    segment,
                    rtol=TOLERANCE,
                    args=(MU, engine, math.sin(phi), math.cos(phi), mass_flow),
                )
            )
            state = states[-1][-1]
            if self.setup.legs > 1 and math.isnan(state[4]):
                raise IntegrationError("the mass is not a number")
        return SegmentedArc(times.ravel(), np.vstack(states), times[:, [0, -1]], np.array(starts), thrust, angle)


def _mass_rate(mass, t, mass_flow):
    """Against the direction of the backward time grid, so the mass drops towards the arrival."""
    return mass_flow


def _segment_times(start, step, segments):
    """Sample times of each segment [TU]. ``start`` and ``step`` in seconds."""
    times = np.empty((segments, SAMPLES))
    for segment in range(segments):
        times[segment] = np.linspace(start, start + step, SAMPLES)
        start = start + step
    return times / TU
