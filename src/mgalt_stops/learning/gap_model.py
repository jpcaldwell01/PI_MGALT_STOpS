"""A model of the solver that predicts by how much the arcs of each leg miss each other.

The cost of a leg is the sum of four squared gaps at the match point: radius, angle, radial and tangential
velocity. The model predicts the gaps with their signs, not the cost. Costs span ten orders of
magnitude and have a sharp minimum, while a gap goes smoothly through zero where the arcs meet. The
gaps also show in which direction to change a member, see ``step``.

Every leg has a network of its own, because its gaps depend on its own variables and little on the legs
before it. The last layer is not taken from the training. Given the values in front of it, the best last
layer is the solution of linear least squares, so it is calculated exactly after each training, on the
inputs of the network as well as its hidden values. Without hidden values the model is a linear fit.
"""

import numpy as np

from mgalt_stops.learning.encoding import Encoding
from mgalt_stops.learning.network import Network
from mgalt_stops.numerics.threads import map_threads
from mgalt_stops.solvers.setup import TU

SMALLEST_SCALE = 1e-3  # of a gap, in tolerances
SMALLEST_SPREAD = 1e-3  # inputs that vary less are treated as if they varied this much


class GapModel:
    def __init__(self, problem, rng, hidden=(48, 48), ridge=1e-2, workers=1):
        self.encoding = Encoding(problem)
        self.setup = problem.setup
        self.hidden = tuple(hidden)
        self.workers = workers
        self.legs = [_LegModel(leg_rng, self.hidden, ridge) for leg_rng in rng.spawn(problem.setup.legs)]

    def fit(self, members, gaps, epochs, linear_members=None):
        """Continue the training with these examples, best first. The last layer uses the first ``linear_members``."""
        work = [
            (leg, inputs, gaps[:, i], epochs, linear_members)
            for i, (leg, inputs) in enumerate(zip(self.legs, self.encoding(members), strict=True))
        ]
        for _ in map_threads(lambda arguments: arguments[0].fit(*arguments[1:]), work, self.workers):
            pass

    def gaps(self, members):
        """Predicted gaps (members, legs, 4)."""
        return np.stack(
            [leg.predict(inputs) for leg, inputs in zip(self.legs, self.encoding(members), strict=True)], axis=1
        )

    def gaps_and_gradients(self, members):
        """Predicted gaps, and their derivatives by the variables of the members (members, legs, 4, genes)."""
        gaps, gradients = [], []
        for number, (leg, inputs) in enumerate(zip(self.legs, self.encoding(members), strict=True)):
            predicted, by_input = leg.predict_with_gradient(inputs)
            gaps.append(predicted)
            gradients.append(self.encoding.gradient(members, number, by_input))
        return np.stack(gaps, axis=1), np.stack(gradients, axis=1)

    def time_gaps(self, members):
        """The part of the cost for the flight times needs no model (members, legs): its square is that part."""
        setup = self.setup
        days = members[:, setup.genes.time_of_flight] - setup.times_of_flight
        return days * self.time_slope

    @property
    def time_slope(self):
        """Change of ``time_gaps`` per day of flight."""
        return np.sqrt(self.setup.time_weight) * 86400 / TU / self.setup.time_tolerance

    def costs(self, members, gaps):
        """The cost that belongs to predicted gaps."""
        return np.sum(gaps**2, axis=(1, 2)) + np.sum(self.time_gaps(members) ** 2, axis=1)


class _LegModel:
    """Gaps of one leg from its inputs."""

    def __init__(self, rng, hidden, ridge):
        self.rng = rng
        self.hidden = hidden
        self.ridge = ridge
        self.network = None
        self.scales = None  # typical size of each gap, which the network learns in units of

    def fit(self, inputs, gaps, epochs, linear_members):
        if self.hidden:
            scales = np.maximum(np.sqrt(np.mean(gaps**2, axis=0)), SMALLEST_SCALE)
            if self.network is None:
                self.network = Network((inputs.shape[1], *self.hidden, gaps.shape[1]), self.rng)
            else:
                self.network.rescale_outputs(self.scales / scales)
            self.scales = scales
            self.network.fit(inputs, gaps / scales, epochs, self.rng)
        self._fit_last_layer(self._features(inputs[:linear_members]), gaps[:linear_members])

    def _features(self, inputs):
        return np.hstack((inputs, self.network.hidden(inputs))) if self.hidden else inputs

    def _fit_last_layer(self, features, gaps):
        """Linear least squares. ``ridge`` keeps the weights small where the examples leave them open."""
        center, spread = features.mean(axis=0), np.maximum(features.std(axis=0), SMALLEST_SPREAD)
        features = (features - center) / spread
        mean_gaps = gaps.mean(axis=0)
        matrix = (features.T @ features).astype(float)
        matrix[np.diag_indices_from(matrix)] += self.ridge * len(features)
        weights = np.linalg.solve(matrix, features.T @ (gaps - mean_gaps)) / spread[:, None]
        self.weights = weights.astype(np.float32)
        self.offset = mean_gaps - center @ weights

    def predict(self, inputs):
        return self._features(inputs) @ self.weights + self.offset

    def predict_with_gradient(self, inputs):
        """Gaps, and their derivatives by the inputs (members, gaps, inputs)."""
        direct = self.weights[: inputs.shape[1]].T
        if not self.hidden:
            return self.predict(inputs), np.broadcast_to(direct, (len(inputs), *direct.shape))
        hidden, slopes = self.network.hidden_gradient(inputs)
        gradient = direct + np.swapaxes(slopes @ self.weights[inputs.shape[1] :], 1, 2)
        return np.hstack((inputs, hidden)) @ self.weights + self.offset, gradient
