"""Adds up what the single steps of a run say: how far it is, how fast, how long it may still take."""

import math
import time
from collections import deque
from collections.abc import Callable
from dataclasses import dataclass, field

from mgalt_stops.numerics.threads import thread_count
from mgalt_stops.progress import SECOND_STAGE, Progress
from mgalt_stops.solvers.result import Evaluation

RATE_WINDOW = 10  # [s], over which the speed is measured
PHASES = {  # parts of a turn that count their steps anew
    "MBH": ("global search", "global basins", "local search", "local basins"),
}


@dataclass
class Turn:
    """One island in one migration round."""

    migration: int
    island: int
    algorithm: str
    started: float
    before: int  # evaluations of the turns before it
    evaluations: int = 0
    score: float = math.inf
    share: float = 0.0  # of its steps that are done
    seconds: float = 0.0
    curve: list[tuple[int, float]] = field(default_factory=list)  # evaluations of the run, lowest score of the turn


@dataclass(frozen=True)
class TimeLeft:
    """An estimate of how long the run still takes [s]."""

    seconds: float
    rough: bool  # some of the islands have not had a turn yet


class Tracker:
    """State of a run. Give it every ``Progress``, and read it whenever you like."""

    def __init__(self, clock: Callable[[], float] = time.perf_counter):
        self.clock = clock
        self.started = self.now = clock()
        self.latest: Progress | None = None
        self.turns: list[Turn] = []
        self.score = math.inf  # lowest of all so far, see ``Problem.scores``
        self.model_quality: float | None = None
        self._best_trajectory: Callable[[], Evaluation] | None = None
        self._trajectory: Evaluation | None = None
        self._first = 0.0  # when the run reported its first step, which is after the solvers were compiled
        self._samples = deque()

    def update(self, progress: Progress):
        """Take in one more step of the run."""
        now = self.now
        self.now = self.clock()
        if not self.turns:
            self._first = now = self.now
        if self.latest is None or (progress.migration, progress.island) != (self.latest.migration, self.latest.island):
            self.turns.append(Turn(progress.migration, progress.island, progress.algorithm, now, self.evaluations))
        self.latest, turn = progress, self.turns[-1]
        turn.evaluations = progress.evaluations
        turn.seconds = self.now - turn.started
        turn.share = _share(progress)
        score = progress.best_cost if progress.best_score is None else progress.best_score
        if score < turn.score:
            turn.score = score
            turn.curve.append((self.evaluations, score))
        if score < self.score:
            self.score, self._best_trajectory, self._trajectory = score, progress.best_trajectory, None
        if progress.model_quality is not None:
            self.model_quality = progress.model_quality
        # A few samples each second are enough
        if not self._samples or self.now - self._samples[-1][0] > RATE_WINDOW / 50:
            self._samples.append((self.now, self.evaluations))
            while len(self._samples) > 2 and self.now - self._samples[1][0] > RATE_WINDOW:
                self._samples.popleft()

    @property
    def goal(self) -> str:
        """Goal of the mission, see ``Mission.goal``."""
        problem = self.latest.problem if self.latest else None
        return problem.goal if problem else "cost"

    @property
    def second_stage(self) -> bool:
        """Whether the islands are done, and the second stage of the goal 'propellant' is at work."""
        return self.latest is not None and self.latest.algorithm == SECOND_STAGE

    @property
    def elapsed(self) -> float:
        """Time since the tracker was made [s]."""
        return self.now - self.started

    @property
    def evaluations(self) -> int:
        """Evaluations of all islands so far."""
        return self.turns[-1].before + self.turns[-1].evaluations if self.turns else 0

    @property
    def rate(self) -> float | None:
        """Evaluations per second in the last seconds."""
        if not self._samples or self.now - self._samples[0][0] < 0.2:
            return None
        start, evaluations = self._samples[0]
        return (self.evaluations - evaluations) / (self.now - start)

    @property
    def share(self) -> float:
        """Which part of its steps the run has done, 0 to 1. Steps take different times, so this is no clock."""
        if not self.latest:
            return 0.0
        islands = self.latest.islands
        turns = (self.latest.migrations + 1) * islands + (self.goal == "propellant")
        return min(1.0, (self.latest.migration * islands + self.latest.island + self.turns[-1].share) / turns)

    @property
    def time_left(self) -> TimeLeft | None:
        """For the islands, from how long each one took in the round before. In the second stage, for that stage."""
        if not self.turns:
            return None
        turn, latest = self.turns[-1], self.latest
        by_steps = turn.seconds * (1 - turn.share) / turn.share if turn.seconds and turn.share else None
        if self.second_stage:
            return self._second_stage_left()
        took = {done.island: done.seconds for done in self.turns[:-1]}  # the last time
        if turn.island in took:
            left = took[turn.island] * (1 - turn.share)
        elif by_steps is not None:
            left = by_steps
            took[turn.island] = turn.seconds + by_steps
        else:
            return None
        rough = len(took) < latest.islands
        typical = sum(took.values()) / len(took)
        durations = [took.get(island, typical) for island in range(latest.islands)]
        left += sum(durations[latest.island + 1 :]) + (latest.migrations - latest.migration) * sum(durations)
        return TimeLeft(left, rough)

    def _second_stage_left(self):
        """From how long the trajectories took so far. Unknown until each thread could finish one."""
        turn, latest = self.turns[-1], self.latest
        mission = latest.problem.mission if latest.problem else None
        threads = thread_count(mission.workers) if mission and mission.parallel else 1
        if latest.step < threads and latest.step < latest.steps or not turn.seconds:
            return None
        half_done = max(0, min(threads, latest.steps - latest.step) - 1) / 2  # the others that are at work, on average
        done = latest.step + half_done
        return TimeLeft(turn.seconds / done * (latest.steps - done), True)

    def trajectory(self) -> Evaluation | None:
        """The best trajectory so far, calculated at the first call after it was found."""
        if self._trajectory is None and self._best_trajectory is not None:
            self._trajectory = self._best_trajectory()
        return self._trajectory

    @property
    def closed(self) -> bool:
        """Whether the best trajectory so far is closed, see ``Problem.is_closed``."""
        if self.score <= 1:
            return True
        # It may also be closed if only the difference from the wanted flight time costs more than 1
        problem = self.latest.problem if self.latest else None
        if problem is None or not problem.setup.time_weight:
            return False
        trajectory = self.trajectory()
        return trajectory is not None and problem.is_closed(trajectory)


def _share(progress):
    """Which part of its turn an island has done, 0 to 1. Each phase of MBH counts as a quarter."""
    phases = PHASES.get(progress.algorithm, (progress.phase,))
    done = phases.index(progress.phase) if progress.phase in phases else 0
    return min(1.0, (done + progress.step / max(progress.steps, 1)) / len(phases))


def clock_time(seconds: float) -> str:
    """0:42, 12:05 or 1:02:05."""
    minutes, seconds = divmod(round(seconds), 60)
    hours, minutes = divmod(minutes, 60)
    return f"{hours}:{minutes:02}:{seconds:02}" if hours else f"{minutes}:{seconds:02}"


def time_left_text(tracker: Tracker) -> str:
    """Like '1:20', '~1:20' if it is rough, and '' if nothing is known yet."""
    left = tracker.time_left
    if left is None:
        return ""
    text = f"{'~' if left.rough else ''}{clock_time(left.seconds)}"
    return f"{text} + second stage" if tracker.goal == "propellant" and not tracker.second_stage else text
