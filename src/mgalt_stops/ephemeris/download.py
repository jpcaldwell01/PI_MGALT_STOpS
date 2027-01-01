"""The ephemeris DE440s of JPL, for missions outside the planet tables of the package.

The file is downloaded once, when a mission first needs it, and kept in a folder of the user. Its source is
https://ssd.jpl.nasa.gov/planets/eph_export.html, and DE440 is described in Park et al., "The JPL Planetary and Lunar
Ephemerides DE440 and DE441", The Astronomical Journal 161:105 (2021).
"""

import hashlib
import logging
import os
import sys
import tempfile
import urllib.request
from pathlib import Path

log = logging.getLogger(__name__)

NAME = "de440s.bsp"
FIRST_YEAR, LAST_YEAR = 1850, 2149  # the full calendar years in the file
SIZE = 32726016  # bytes
SHA256 = "c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2"
SOURCES = (  # the same file. The second one is for when the first cannot be reached
    "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp",
    "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp",
)
TIMEOUT = 30  # without any data [s]
FOLDER_VARIABLE = "MGALT_STOPS_DATA"  # environment variable with another folder for the file


def data_folder() -> Path:
    """Where the file is kept: the folder in ``MGALT_STOPS_DATA``, or the usual one for such data of a user."""
    if os.environ.get(FOLDER_VARIABLE):
        return Path(os.environ[FOLDER_VARIABLE]).expanduser()
    home = Path.home()
    if sys.platform == "win32":
        return Path(os.environ.get("LOCALAPPDATA") or home / "AppData" / "Local") / "mgalt-stops"
    if sys.platform == "darwin":
        return home / "Library" / "Caches" / "mgalt-stops"
    return Path(os.environ.get("XDG_CACHE_HOME") or home / ".cache") / "mgalt-stops"


def planet_file() -> Path:
    """The file DE440s. Downloads it from JPL if it is not there yet (33 MB).

    Raises ConnectionError, with what to do about it, if that is not possible.
    """
    path = data_folder() / NAME
    if path.is_file() and path.stat().st_size == SIZE:
        return path
    problems = []
    for source in SOURCES:
        log.info("Downloading planet data of JPL (33 MB, only once) from %s", source)
        try:
            _download(source, path)
        except (OSError, ValueError) as error:  # of the network, the disk or the check
            problems.append(f"{source}: {error}")
        else:
            log.info("Saved as %s", path)
            return path
    raise ConnectionError(
        f"the planet data of JPL could not be downloaded ({'; '.join(problems)}). Without internet, copy {NAME} from "
        f"another computer to {path.parent}, or name another file of JPL with ephemeris='jplEphem' and ephemeris_file"
    )


def _download(source, path):
    """Save the file only if it is complete and the right one."""
    path.parent.mkdir(parents=True, exist_ok=True)
    checksum, size = hashlib.sha256(), 0
    # A name of its own, as several programs may download at the same time
    handle, unfinished = tempfile.mkstemp(dir=path.parent, prefix=NAME, suffix=".unfinished")
    try:
        with os.fdopen(handle, "wb") as file, urllib.request.urlopen(source, timeout=TIMEOUT) as answer:
            while (block := answer.read(1 << 20)) and size <= SIZE:
                file.write(block)
                checksum.update(block)
                size += len(block)
        if checksum.hexdigest() != SHA256:
            raise ValueError(f"the file is damaged or has changed ({size} bytes instead of {SIZE})")
        os.chmod(unfinished, 0o644)  # so that others can read it too, in a shared folder
        os.replace(unfinished, path)
    finally:
        Path(unfinished).unlink(missing_ok=True)
