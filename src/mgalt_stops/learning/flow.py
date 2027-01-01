"""A small generative model: a network that turns random numbers into examples like those it has learned from.

An ordinary network gives one answer for each question. But the same leg can be flown in several ways, and their average
is mostly not one of them. A generative model gives a different answer each time, and each kind about as often as it
was among the examples.

This one is a flow (Y. Lipman et al., Flow Matching for Generative Modeling, arXiv 2210.02747), a close and simpler
relative of the diffusion models that J. Graebner and R. Beeson used for costates (arXiv 2501.07005). Picture a cloud
of random points, drawn from a normal distribution, that drifts for a time from 0 to 1 until it has the shape of the
examples. The network only learns the velocity of the drift, for every place, time and question. For the training, a
random point x0 is joined with an example x1 by a straight line. At the time t it is at (1 - t) * x0 + t * x1, and
its velocity is x1 - x0. Learning these is plain least squares, as for any network. Where lines cross, the
network learns their average velocity, and with it a cloud drifts to the right shape.

To get an answer, draw a random point and follow the velocity in ``STEPS`` small steps.
"""

from pathlib import Path

import numpy as np

from mgalt_stops.learning.network import FLOAT, Network

STEPS = 20
BATCH, RATE = 256, 2e-3
FARTHEST = 5.0  # standard deviations from the mean that a question may have. Further out the network only guesses
VERSION = 1  # of the files


class Flow:
    """Draws answers (n, answers) to questions (n, questions)."""

    def __init__(self, questions: int, answers: int, hidden, rng):
        self.hidden = tuple(hidden)
        self.network = Network((questions + answers + _CLOCK, *self.hidden, answers), rng)
        self.question_scale = np.zeros(questions), np.ones(questions)  # mean and standard deviation of the examples
        self.answer_scale = np.zeros(answers), np.ones(answers)

    def fit(self, questions, answers, steps, rng, batch=BATCH) -> float:
        """Learn from examples, in about ``steps`` steps with ``batch`` of them each.

        Returns the mean squared error of the velocity at the end. It does not fall to zero, because different lines
        cross in the same place.
        """
        self.question_scale, self.answer_scale = _scale_of(questions), _scale_of(answers)
        # Few examples fill a batch several times, each time with other random points
        copies = -(-batch // len(answers))
        questions = np.repeat(self._scaled(questions), copies, axis=0)
        ends = np.repeat(_apply(self.answer_scale, answers), copies, axis=0)
        epochs, error = max(1, round(steps / (len(ends) // batch))), np.nan
        for epoch in range(epochs):
            starts, times = rng.standard_normal(ends.shape), rng.random((len(ends), 1))
            inputs = np.hstack((questions, (1 - times) * starts + times * ends, _clock(times)))
            part = epoch / epochs, (epoch + 1) / epochs
            error = self.network.fit(inputs, ends - starts, 1, rng, rate=RATE, batch=batch, part=part)
        return error

    def draw(self, questions, rng) -> np.ndarray:
        """One random answer to each question."""
        mean, spread = self.answer_scale
        count, size = len(questions), len(mean)
        # Most of the input stays the same from step to step
        inputs = np.hstack((self._scaled(questions), np.zeros((count, size + _CLOCK)))).astype(FLOAT)
        points = rng.standard_normal((count, size)).astype(FLOAT)
        for step in range(STEPS):
            inputs[:, -size - _CLOCK : -_CLOCK] = points
            inputs[:, -_CLOCK:] = _clock(np.full((1, 1), (step + 0.5) / STEPS))
            points += self.network(inputs) / FLOAT(STEPS)
        return mean + spread * points

    def _scaled(self, questions):
        """Questions in standard deviations from the mean, limited to ``FARTHEST``."""
        return np.clip(_apply(self.question_scale, questions), -FARTHEST, FARTHEST)

    def save(self, path: Path, **notes):
        """Write the model to a file. ``notes`` are kept with it, for people."""
        arrays = {f"weights_{i}": w for i, w in enumerate(self.network.weights)}
        arrays |= {f"biases_{i}": b for i, b in enumerate(self.network.biases)}
        np.savez_compressed(
            path,
            version=VERSION,
            hidden=self.hidden,
            question_scale=np.array(self.question_scale, FLOAT),
            answer_scale=np.array(self.answer_scale, FLOAT),
            **arrays,
            **{f"note_{name}": note for name, note in notes.items()},
        )

    @classmethod
    def load(cls, path: Path, questions: int, answers: int) -> "Flow":
        """Read a model, and check that it is complete and answers such questions."""
        try:
            with np.load(path) as file:
                if int(file["version"]) != VERSION:
                    raise ValueError(f"{path} has version {file['version']}, and this package reads {VERSION}")
                flow = cls(questions, answers, file["hidden"].tolist(), np.random.default_rng(0))
                flow.question_scale = tuple(file["question_scale"].astype(float))
                flow.answer_scale = tuple(file["answer_scale"].astype(float))
                layers = range(len(flow.network.weights))
                weights = tuple(file[f"weights_{i}"] for i in layers)
                biases = tuple(file[f"biases_{i}"] for i in layers)
        except KeyError as error:
            raise ValueError(f"{path} is not a complete model: {error}") from error
        expected = [w.shape for w in (*flow.network.weights, *flow.network.biases)] + [(questions,), (answers,)]
        found = [w.shape for w in (*weights, *biases)] + [flow.question_scale[0].shape, flow.answer_scale[0].shape]
        if found != expected or not all(np.isfinite(w).all() for w in (*weights, *biases)):
            raise ValueError(f"{path} does not hold a model for {questions} circumstances and {answers} choices")
        flow.network.weights, flow.network.biases = weights, biases
        return flow


_CLOCK = 5  # inputs for the time


def _clock(times):
    """The time (n, 1), and waves that help the network to tell early from late."""
    waves = [wave(turns * np.pi * times) for turns in (1, 2) for wave in (np.sin, np.cos)]
    return np.hstack((times, *waves))


def _scale_of(values):
    """Mean and standard deviation of each column."""
    return values.mean(axis=0), np.maximum(values.std(axis=0), 1e-3)


def _apply(scale, values):
    """Values with a mean of 0 and a standard deviation of 1."""
    mean, spread = scale
    return (values - mean) / spread
