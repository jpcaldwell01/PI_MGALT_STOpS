"""Work on several cores. Compiled code runs without Python's global lock, so threads are enough."""

import os
from collections.abc import Callable, Iterable, Iterator
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from threading import Event

LISTEN = 0.5  # [s] between two looks for Ctrl+C, which cannot interrupt a longer wait on Windows


def map_threads(function: Callable, items: Iterable, workers: int) -> Iterator:
    """Results of ``function`` for each item, in the order of the items.

    ``workers`` is the number of threads: -1 for one per core, -2 for one less, and so on.
    """
    workers = thread_count(workers)
    if workers == 1:
        yield from map(function, items)
        return
    pool = ThreadPoolExecutor(workers)
    try:
        yield from pool.map(function, items)
    finally:
        pool.shutdown(cancel_futures=True)  # after an error or Ctrl+C, do not start the rest


def map_as_finished(function: Callable, items: Iterable, workers: int, stop: Event | None = None) -> Iterator[tuple]:
    """Like ``map_threads``, but each result comes as soon as it is there, as a pair with the number of its item.

    After an error or Ctrl+C the calls that have begun go on to their end. ``stop`` is set then, for those that ask it.
    """
    if thread_count(workers) == 1:
        yield from enumerate(map(function, items))
        return
    pool = ThreadPoolExecutor(thread_count(workers))
    try:
        number = {pool.submit(function, item): i for i, item in enumerate(items)}
        waiting = set(number)
        while waiting:
            finished, waiting = wait(waiting, LISTEN, FIRST_COMPLETED)
            for future in sorted(finished, key=number.get):
                yield number[future], future.result()
    finally:
        if stop:
            stop.set()
        pool.shutdown(cancel_futures=True)


def thread_count(workers: int) -> int:
    """The number of threads that ``workers`` stands for, see ``map_threads``."""
    return workers if workers >= 0 else max(1, (os.cpu_count() or 1) + 1 + workers)
