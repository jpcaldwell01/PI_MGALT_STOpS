"""What all monitors have in common."""

import logging

from mgalt_stops.monitoring.tracker import Tracker
from mgalt_stops.progress import Progress, ProgressCallback

log = logging.getLogger(__name__)


class Monitor:
    """Shows a run in some way. It works in the thread of the run, between two steps, and must never stop the run."""

    def __init__(self):
        self.tracker = Tracker()
        self.failed = False

    def __call__(self, progress: Progress):
        self._safely(self._follow, progress)

    def __enter__(self):
        return self

    def __exit__(self, kind, error, traceback):
        self._safely(self.close, kind is not None)

    def _follow(self, progress):
        """What a step of the run leads to."""
        self.tracker.update(progress)
        self.show()

    def _safely(self, work, *arguments):
        """Do ``work``. After its first error, report that once and do nothing any more."""
        if self.failed:
            return
        try:
            work(*arguments)
        except Exception as error:
            self.failed = True
            log.warning("%s stopped, and the run goes on without it: %r", type(self).__name__, error)
            log.debug("Why it stopped:", exc_info=True)

    def show(self):
        """Called after every step of the run. Has to decide itself how often it is worth to do something."""
        raise NotImplementedError

    def close(self, stopped: bool):
        """Called once at the end. ``stopped`` is whether the run ended early."""


def combine(*callbacks: ProgressCallback) -> ProgressCallback:
    """One function for ``on_progress`` that calls several."""

    def call_all(progress):
        for callback in callbacks:
            callback(progress)

    return call_all
