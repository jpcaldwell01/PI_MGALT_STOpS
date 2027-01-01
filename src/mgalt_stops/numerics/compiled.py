"""How the numerical core is compiled with Numba.

``compiled`` is for functions of numbers, arrays and named tuples. Their machine code is kept on
disk, so only the first run on a computer has to compile. ``generic`` is for functions that take
other functions as arguments. They become part of the compiled function that calls them.

Set the environment variable NUMBA_DISABLE_JIT=1 to run everything as plain Python, e.g. in a debugger.
"""

import functools
import hashlib
import logging
from pathlib import Path

import numba

log = logging.getLogger(__name__)

# Division by zero gives inf or nan, as in numpy. Threads may run compiled code at the same time.
OPTIONS = {"error_model": "numpy", "nogil": True}


def _source_version():
    """Changes with every file that holds compiled code or constants used by it."""
    package = Path(__file__).parents[1]
    files = [
        file for folder in ("numerics", "ephemeris", "solvers") for file in sorted((package / folder).glob("*.py"))
    ]
    return hashlib.sha256(b"".join(file.read_bytes() for file in files)).hexdigest()[:12]


SOURCE_VERSION = _source_version()


def compiled(function):
    """Compile a function when it is first called, and keep the result on disk.

    Numba only notices changes in the file of the function itself, not in the functions and
    constants it uses from other files. It files its results under the function's name, so the
    version of the sources becomes part of the name.
    """
    function.__qualname__ += f"_{SOURCE_VERSION}"
    try:
        return numba.njit(cache=True, **OPTIONS)(function)
    except RuntimeError:  # neither the package folder nor the user's cache folder is writable
        _warn_without_cache()
        return numba.njit(**OPTIONS)(function)


@functools.cache  # once is enough
def _warn_without_cache():
    """Say once that the compiled code cannot be kept."""
    log.warning(
        "Every run has to compile the solvers again, because the compiled code cannot be kept. "
        "Set NUMBA_CACHE_DIR to a folder that can be written."
    )


def generic(function):
    """Compile a function that takes compiled functions as arguments."""
    return numba.njit(forceinline=True, **OPTIONS)(function)
