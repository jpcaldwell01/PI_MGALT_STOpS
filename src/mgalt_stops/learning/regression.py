"""A model that predicts numbers from examples: a linear fit with the help of a small network.

The network turns the inputs into a few hidden values, which bend and combine them. The prediction is a weighted sum
of the inputs and of these values. The weights are not taken from the training of the network: given the
values, the best ones are the solution of linear least squares, so they are calculated exactly. Without hidden values
all that is left is a linear fit.

Networks that begin with different random weights make different mistakes where there are few examples. So a few of
them are trained, and the prediction is their average.
"""

import numpy as np

from mgalt_stops.learning.network import FLOAT, Network

SMALLEST_SPREAD = 1e-3  # inputs that vary less are treated as if they varied this much
RIDGE = 0.1  # keeps the weights small where the examples leave them open


class Regression:
    """Predicts one number for each row of inputs."""

    def __init__(self, hidden, copies: int, rng):
        self.hidden = tuple(hidden)
        self.rngs = rng.spawn(copies if self.hidden else 1)  # without a network all copies are the same
        self.fits = []

    def fit(self, inputs, targets, epochs: int):
        """Learn from these examples only, whatever the model has learned before."""
        inputs, targets = np.asarray(inputs, FLOAT), np.asarray(targets, float)[:, None]
        scale = max(float(targets.std()), 1e-9)
        self.fits = []
        for rng in self.rngs:
            network = None
            if self.hidden:
                network = Network((inputs.shape[1], *self.hidden, 1), rng)
                network.fit(inputs, (targets - targets.mean()) / scale, epochs, rng)
            self.fits.append((network, *_least_squares(_features(network, inputs), targets)))

    def __call__(self, inputs) -> np.ndarray:
        """Predictions for rows of inputs: the average of all copies."""
        inputs = np.asarray(inputs, FLOAT)
        return np.mean([_features(net, inputs) @ weights + offset for net, weights, offset in self.fits], axis=0)[:, 0]


def _features(network, inputs):
    """The inputs and the hidden values, which the prediction is a weighted sum of."""
    return inputs if network is None else np.hstack((inputs, network.hidden(inputs)))


def _least_squares(features, targets):
    """Weights and offset."""
    center, spread = features.mean(axis=0), np.maximum(features.std(axis=0), SMALLEST_SPREAD)
    scaled = ((features - center) / spread).astype(float)
    matrix = scaled.T @ scaled
    matrix[np.diag_indices_from(matrix)] += RIDGE * len(features)
    weights = np.linalg.solve(matrix, scaled.T @ (targets - targets.mean())) / spread[:, None]
    return weights, targets.mean() - center @ weights
