"""A small neural network and its training, compiled with Numba.

A network is a chain of layers. Each one multiplies its input by a matrix of weights, adds a vector of
biases and bends the result with ``bend``, except for the last layer. With enough hidden values in
between, such a chain can follow any smooth function. Training starts from random weights and moves
them, a small step at a time, against the gradient of the squared error over a few examples (a batch).
One pass over all examples is an epoch. The size of each step follows Adam (Kingma and Ba, 2015), which
divides the averaged gradient of every weight by its usual size.

Inputs and targets should have a size of about 1, see ``encoding``.
"""

import numpy as np

from mgalt_stops.numerics.compiled import compiled

BATCH = 64
FLOAT = np.float32  # twice as fast as double precision, and more than exact enough for a model


class Network:
    """Function from rows of ``sizes[0]`` numbers to rows of ``sizes[-1]`` numbers, at first a random one."""

    def __init__(self, sizes, rng):
        pairs = list(zip(sizes, sizes[1:], strict=False))
        self.weights = tuple((rng.standard_normal(pair) / np.sqrt(pair[0])).astype(FLOAT) for pair in pairs)
        self.biases = tuple(np.zeros(size, FLOAT) for _, size in pairs)
        # Averages of the gradient and of its square, for Adam
        self._means = tuple(np.zeros((2, *w.shape), FLOAT) for w in self.weights)
        self._bias_means = tuple(np.zeros((2, len(b)), FLOAT) for b in self.biases)
        self._steps = 0

    def __call__(self, inputs):
        return self.hidden(inputs) @ self.weights[-1] + self.biases[-1]

    def hidden(self, inputs):
        """Values in front of the last layer (rows, sizes[-2])."""
        for weights, biases in zip(self.weights[:-1], self.biases[:-1], strict=True):
            inputs = bend(inputs @ weights + biases)
        return inputs

    def hidden_gradient(self, inputs):
        """``hidden``, and its derivatives by the inputs (rows, sizes[0], sizes[-2])."""
        gradient = None
        for weights, biases in zip(self.weights[:-1], self.biases[:-1], strict=True):
            straight = inputs @ weights + biases
            inputs = bend(straight)
            slope = (1 + straight**2) ** FLOAT(-1.5)
            gradient = (weights if gradient is None else gradient @ weights) * slope[:, None, :]
        return inputs, gradient

    def rescale_outputs(self, factors):
        """Multiply every output by a factor."""
        self.weights[-1][:] *= factors.astype(FLOAT)
        self.biases[-1][:] *= factors.astype(FLOAT)

    def fit(self, inputs, targets, epochs, rng, rate=3e-3, batch=BATCH) -> float:
        """Continue the training on these examples. Returns the mean squared error in the last epoch.

        The size of the steps starts with ``rate`` and falls to zero. ``rng`` puts the examples in a new
        order for every epoch. Those that do not fill a batch wait for the next epoch.
        """
        count = len(inputs)
        batch = min(batch, count)
        if not count or not epochs:
            return np.nan
        orders = np.array([rng.permutation(count) for _ in range(epochs)])
        steps = epochs * (count // batch)
        rates = (rate * np.sqrt(1 - np.arange(steps) / steps)).astype(FLOAT)
        error = _train(
            self.weights,
            self.biases,
            self._means,
            self._bias_means,
            self._steps,
            np.ascontiguousarray(inputs, FLOAT),
            np.ascontiguousarray(targets, FLOAT),
            orders,
            batch,
            rates,
        )
        self._steps += steps
        return error

    def gradients(self, inputs, targets):
        """Half the derivatives of the squared error by the weights and biases of each layer, for an example
        on average."""
        slopes, bias_slopes = [np.empty_like(w) for w in self.weights], [np.empty_like(b) for b in self.biases]
        inputs, targets = (np.ascontiguousarray(values, FLOAT) for values in (inputs, targets))
        _gradients(self.weights, self.biases, inputs, targets, tuple(slopes), tuple(bias_slopes))
        return slopes, bias_slopes


def bend(values):
    """Smooth step from -1 to 1. Does the same as the more common tanh, but is faster to calculate."""
    return values / np.sqrt(1 + values**2)


@compiled
def _train(weights, biases, means, bias_means, steps, inputs, targets, orders, batch, rates):
    batches = len(inputs) // batch
    slopes, bias_slopes = [np.empty_like(w) for w in weights], [np.empty_like(b) for b in biases]
    error = 0.0
    for epoch in range(len(orders)):
        error = 0.0
        for number in range(batches):
            chosen = orders[epoch, number * batch : (number + 1) * batch]
            error += _gradients(weights, biases, inputs[chosen], targets[chosen], slopes, bias_slopes)
            done = epoch * batches + number
            for i in range(len(weights)):
                _adam(weights[i].ravel(), slopes[i].ravel(), means[i].reshape(2, -1), steps + done + 1, rates[done])
                _adam(biases[i], bias_slopes[i], bias_means[i], steps + done + 1, rates[done])
    return error / batches


@compiled
def _gradients(weights, biases, inputs, targets, slopes, bias_slopes):
    """Returns the mean squared error, and fills in ``slopes``: half the derivative of the squared error by
    each weight and bias, summed over the outputs and averaged over the examples."""
    layers = len(weights)
    values, bends = [inputs], [inputs]  # of each layer, the first of ``bends`` has no use
    for i in range(layers):
        value = np.dot(values[i], weights[i]) + biases[i]
        bends.append(_bend_in_place(value) if i < layers - 1 else value)
        values.append(value)

    # From the last layer to the first, ``error`` is the derivative by what goes into the bend
    error = values[layers] - targets
    mean_error = np.mean(error**2)
    error /= np.float32(len(inputs))
    for i in range(layers - 1, -1, -1):
        slopes[i][:] = np.dot(values[i].T, error)
        for k in range(len(biases[i])):
            bias_slopes[i][k] = np.sum(error[:, k])
        if i > 0:
            error = np.dot(error, weights[i].T) * bends[i]
    return mean_error


@compiled
def _bend_in_place(values):
    """``bend``, and its derivative."""
    one = np.float32(1)
    slopes = np.empty_like(values)
    flat, flat_slopes = values.ravel(), slopes.ravel()
    for i in range(len(flat)):
        share = one / np.sqrt(one + flat[i] * flat[i])
        flat[i] *= share
        flat_slopes[i] = share * share * share
    return slopes


@compiled
def _adam(parameters, gradient, means, step, rate):
    first, second, tiny = np.float32(0.1), np.float32(0.001), np.float32(1e-8)
    # The averages start at zero, which makes them too small in the first steps
    first_correction = np.float32(1 / (1 - 0.9**step))
    second_correction = np.float32(1 / (1 - 0.999**step))
    mean, square = means[0], means[1]
    for i in range(len(parameters)):
        mean[i] += first * (gradient[i] - mean[i])
        square[i] += second * (gradient[i] * gradient[i] - square[i])
        parameters[i] -= rate * mean[i] * first_correction / (np.sqrt(square[i] * second_correction) + tiny)
