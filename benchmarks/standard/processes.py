"""Runs the cases of a benchmark side by side."""

import os
from concurrent.futures import ProcessPoolExecutor


def side_by_side(function, cases, workers=None, chunksize=1):
    """The results in the order of the cases, from one process for each logical core if ``workers`` is not given.

    Each process gets one thread for linear algebra. With one for each core, OpenBLAS reserves 1 GB in every process,
    and 16 of them fill the memory of a laptop.
    """
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    with ProcessPoolExecutor(workers or os.cpu_count()) as pool:
        return list(pool.map(function, cases, chunksize=chunksize))
