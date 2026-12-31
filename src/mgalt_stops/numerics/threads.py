"""Work on several cores. Compiled code runs without Python's global lock, so threads are enough."""

import os
from collections.abc import Callable, Iterable, Iterator
from concurrent.futures import ThreadPoolExecutor


def map_threads(function: Callable, items: Iterable, workers: int) -> Iterator:
    """Results of ``function`` for each item, in the order of the items.

    ``workers`` is the number of threads: -1 for one per core, -2 for one less, and so on.
    """
    if workers < 0:
        workers = max(1, (os.cpu_count() or 1) + 1 + workers)
    if workers == 1:
        yield from map(function, items)
        return
    pool = ThreadPoolExecutor(workers)
    try:
        yield from pool.map(function, items)
    finally:
        pool.shutdown(cancel_futures=True)  # after an error or Ctrl+C, do not start the rest
