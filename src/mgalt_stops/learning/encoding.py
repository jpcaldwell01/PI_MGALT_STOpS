"""Members as inputs of a network.

A network learns best from numbers of a size of about 1 in which similar trajectories look similar. The
variables of a member are not like that: Julian dates are huge, thrust angles of 359 and 1 deg are almost
the same, and a planet matters by its position, not by the date. So each leg gets inputs of its own,
made of what its cost depends on:

- departure date and time of flight, scaled to -1 to 1 between their limits
- where the planets are then: cosine and sine of both longitudes and of the angle between them
- the steering. Costates, and the thrust direction at the start of the arc that the first two of them give.
  For direct solvers the parts of the thrust along and across the flight, and its size, for each segment
- the controls of the flyby at the end of the leg. Its side of the planet only matters for the next leg
- for later legs what the earlier ones leave behind: the time since launch, which stands for the burned
  propellant, and the flyby at the start with the length and the thrust of the leg before it
"""

import numpy as np

from mgalt_stops.solvers.setup import SEGMENTED

SMALLEST = 1e-9  # keeps the direction of two costates of zero finite


class Encoding:
    """The inputs of each leg, and their derivatives by the variables of a member."""

    def __init__(self, problem):
        space, ephemeris = problem.space, problem.setup.ephemeris
        self.layout = space.layout
        self.low = space.low
        self.ranges = np.where(space.high > space.low, space.high - space.low, 1.0)
        self.longest = np.sum(space.high[[self.layout.time_of_flight(leg) for leg in range(self.layout.legs)]])
        self.segmented = problem.mission.solver in SEGMENTED
        self.full_thrust = problem.setup.thrust if problem.setup.variable_thrust else 1.0
        self._dates = ephemeris.jd
        self._longitudes = [
            np.unwrap(np.arctan2(ephemeris.positions[3 * body + 1], ephemeris.positions[3 * body]))
            for body in range(self.layout.legs + 1)
        ]

    def __call__(self, members) -> list[np.ndarray]:
        """The inputs of every leg, each an array (members, inputs of that leg)."""
        return [np.hstack([values for values, _ in self._blocks(members, leg)]) for leg in range(self.layout.legs)]

    def gradient(self, members, leg, output_gradient):
        """Derivatives by the variables of the members (members, outputs, genes), for one leg.

        ``output_gradient`` (members, outputs, inputs) holds those by the inputs of the leg. The chain rule
        joins them. A departure after a flyby counts for the launch date and the flights that it follows from.
        """
        layout = self.layout
        result = np.zeros((*output_gradient.shape[:2], layout.size))
        first = 0
        for values, slopes in self._blocks(members, leg):
            columns = output_gradient[:, :, first : first + values.shape[1]]
            first += values.shape[1]
            for genes, slope in slopes:
                if isinstance(genes, int):  # one variable that all inputs of the block depend on
                    result[:, :, genes] += np.sum(columns * slope[:, None], axis=2)
                else:
                    result[:, :, genes] += columns * slope[:, None]
        for later in range(leg, 0, -1):
            by_date = result[:, :, layout.departure(later)].copy()
            result[:, :, layout.departure(later)] = 0
            result[:, :, layout.departure(later - 1)] += by_date
            result[:, :, layout.time_of_flight(later - 1)] += by_date
        return result

    def _blocks(self, members, leg):
        """The inputs of a leg in groups (values, slopes), with values (members, inputs of the group).

        ``slopes`` lists (genes, derivatives): the derivative of each input of the group by a gene of its
        own, or by the same one if ``genes`` is a single number.
        """
        layout = self.layout
        departure, flight = layout.departure(leg), layout.time_of_flight(leg)
        yield self._scaled(members, slice(departure, departure + 1))
        yield self._scaled(members, slice(flight, flight + 1))
        yield self._planets(members, leg)

        first, last = layout.steering_genes(leg).start, layout.steering_genes(leg).stop
        if self.segmented:
            thrust = _single(members[:, first:last:2] / self.full_thrust)
            angle = _single(np.radians(members[:, first + 1 : last : 2]))
            cos, sin = np.cos(angle), np.sin(angle)
            thrusts, angles, unit = slice(first, last, 2), slice(first + 1, last, 2), 1 / self.full_thrust
            yield thrust * cos, [(thrusts, cos * unit), (angles, -sin * np.radians(thrust))]
            yield thrust * sin, [(thrusts, sin * unit), (angles, cos * np.radians(thrust))]
            yield thrust, [(thrusts, np.full_like(thrust, unit))]
        else:
            yield self._plain(members, slice(first, last))
            for gene in range(first, last, 3):
                pair = members[:, gene : gene + 2]
                size = np.sqrt(np.sum(pair**2, axis=1, keepdims=True)) + SMALLEST
                direction = pair / size
                x, y = direction[:, :1], direction[:, 1:]
                by_first, by_second = np.hstack((y, -x)) * y / size, np.hstack((-y, x)) * x / size
                yield _single(direction), [(gene, by_first), (gene + 1, by_second)]

        if leg < layout.legs - 1:
            yield self._plain(members, layout.controls(leg))
        if leg > 0:
            elapsed = (members[:, [departure]] - members[:, [0]]) / self.longest
            rate = np.full_like(elapsed, 1 / self.longest)
            yield _single(elapsed), [(departure, rate), (0, -rate)]
            if layout.sides:
                yield self._scaled(members, slice(layout.side(leg - 1), layout.side(leg - 1) + 1))
            periapsis, flight = layout.periapsis(leg - 1), layout.time_of_flight(leg - 1)
            yield self._scaled(members, slice(periapsis, periapsis + 1))
            yield self._plain(members, layout.controls(leg - 1))
            yield self._scaled(members, slice(flight, flight + 1))
            if self.segmented:
                before = layout.steering_genes(leg - 1)
                thrusts = range(before.start, before.stop, 2)
                share = 1 / (len(thrusts) * self.full_thrust)
                average = np.sum(members[:, before][:, 0::2], axis=1, keepdims=True) * share
                yield _single(average), [(gene, np.full_like(average, share)) for gene in thrusts]

    def _scaled(self, members, genes):
        """Variables from -1 to 1 between their limits."""
        values = 2 * (members[:, genes] - self.low[genes]) / self.ranges[genes] - 1
        return _single(values), [(genes, np.broadcast_to(2 / self.ranges[genes], values.shape))]

    def _plain(self, members, genes):
        values = members[:, genes]
        return _single(values), [(genes, np.ones_like(values))]

    def _planets(self, members, leg):
        """Cosine and sine of the longitude at the departure, that at the arrival, and their difference."""
        departure, flight = self.layout.departure(leg), self.layout.time_of_flight(leg)
        start, start_rate = self._longitude(leg, members[:, departure])
        end, end_rate = self._longitude(leg + 1, members[:, departure] + members[:, flight])
        angles = np.stack((start, end, end - start), axis=1)
        by_departure = np.stack((start_rate, end_rate, end_rate - start_rate), axis=1)
        by_flight = np.stack((np.zeros_like(end_rate), end_rate, end_rate), axis=1)
        cos, sin = np.cos(angles), np.sin(angles)
        slopes = [
            (gene, np.hstack((-sin * rate, cos * rate)))
            for gene, rate in ((departure, by_departure), (flight, by_flight))
        ]
        return _single(np.hstack((cos, sin))), slopes

    def _longitude(self, body, dates):
        """Of a planet [rad], and its change per day."""
        table, times = self._longitudes[body], self._dates
        after = np.clip(np.searchsorted(times, dates), 1, len(times) - 1)
        rate = (table[after] - table[after - 1]) / (times[after] - times[after - 1])
        return table[after] + (dates - times[after]) * rate, rate


def _single(values):
    """In single precision, which is several times faster for sines and cosines."""
    return values.astype(np.float32)
