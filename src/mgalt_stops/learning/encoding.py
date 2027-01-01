"""Members as inputs of a model.

A model learns best from numbers of a size of about 1 in which similar trajectories look similar. The variables of a
member are not like that: Julian dates are huge, thrust angles of 359 and 1 deg are almost the same, and a
planet matters by its position, not by the date. So each leg gives these inputs:

- departure date and time of flight, scaled to -1 to 1 between their limits
- where the planets are then: cosine and sine of both longitudes and of the angle between them
- the steering. Costates, and the thrust direction at the start of the arc that the first two of them give. For
  direct solvers the parts of the thrust along and across the flight, and its size, for each segment
- the periapsis and the controls of the flyby at its end, and its side of the planet if that can change
"""

import numpy as np

from mgalt_stops.learning.legs import planet_places
from mgalt_stops.solvers.setup import SEGMENTED


def encode(problem, members) -> np.ndarray:
    """Inputs (members, inputs)."""
    layout, blocks = problem.space.layout, []
    for leg in range(layout.legs):
        departure, flight = layout.departure(leg), layout.time_of_flight(leg)
        blocks += [_scaled(problem, members, departure), _scaled(problem, members, flight)]
        dates = members[:, departure], members[:, departure] + members[:, flight]
        start, end = (planet_places(problem.setup.ephemeris, leg + i, date).angle for i, date in enumerate(dates))
        for angle in (start, end, end - start):
            blocks += [np.cos(angle), np.sin(angle)]

        steering = members[:, layout.steering_genes(leg)]
        if problem.mission.solver in SEGMENTED:
            thrust = steering[:, 0::2] / (problem.setup.thrust if problem.setup.variable_thrust else 1)
            angles = np.radians(steering[:, 1::2])
            blocks += [thrust * np.cos(angles), thrust * np.sin(angles), thrust]
        else:
            first_two = steering.reshape(len(members), -1, 3)[:, :, :2]
            size = np.linalg.norm(first_two, axis=2, keepdims=True)
            blocks += [steering, (first_two / np.maximum(size, 1e-9)).reshape(len(members), -1)]

        if leg < layout.legs - 1:
            blocks += [_scaled(problem, members, layout.periapsis(leg)), members[:, layout.controls(leg)]]
            if layout.sides:
                blocks.append(_scaled(problem, members, layout.side(leg)))
    return np.column_stack(blocks)


def _scaled(problem, members, gene):
    """A variable from -1 to 1 between its limits."""
    low, high = problem.space.low[gene], problem.space.high[gene]
    return 2 * (members[:, gene] - low) / (high - low if high > low else 1) - 1
