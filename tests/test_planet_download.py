"""The file of JPL for missions outside the planet tables. Nothing here uses the internet."""

import hashlib
from datetime import datetime

import adapter
import numpy as np
import pytest

CONTENT = b"planets" * 300000  # more than one block


@pytest.fixture
def source(monkeypatch, tmp_path):
    """A small file in place of the one of JPL. Returns where it is, and where it will be kept."""
    original = tmp_path / "jpl" / "de440s.bsp"
    original.parent.mkdir()
    original.write_bytes(CONTENT)
    monkeypatch.setenv("MGALT_STOPS_DATA", str(tmp_path / "data"))
    monkeypatch.setattr(adapter.download, "SIZE", len(CONTENT))
    monkeypatch.setattr(adapter.download, "SHA256", hashlib.sha256(CONTENT).hexdigest())
    missing = (tmp_path / "nothing.bsp").as_uri()
    monkeypatch.setattr(adapter.download, "SOURCES", (missing, original.as_uri()))
    return original, tmp_path / "data" / "de440s.bsp"


def test_file_is_downloaded_once_and_from_the_source_that_works(source):
    original, kept = source
    assert adapter.download.planet_file() == kept
    assert kept.read_bytes() == CONTENT
    original.unlink()
    assert adapter.download.planet_file() == kept


def test_half_a_file_is_replaced(source):
    kept = source[1]
    kept.parent.mkdir()
    kept.write_bytes(CONTENT[:1000])
    assert adapter.download.planet_file().read_bytes() == CONTENT


@pytest.mark.parametrize("content", [CONTENT[:-1], b"x" + CONTENT[1:], CONTENT * 3, b"<html>Please log in</html>"])
def test_wrong_files_are_not_kept(source, content):
    original, kept = source
    original.write_bytes(content)
    with pytest.raises(ConnectionError, match="damaged or has changed"):
        adapter.download.planet_file()
    assert list(kept.parent.iterdir()) == []


def test_error_without_internet_says_what_to_do(source, capsys):
    original, kept = source
    original.unlink()
    with pytest.raises(ConnectionError) as error:
        adapter.download.planet_file()
    assert str(kept.parent) in str(error.value) and "ephemeris_file" in str(error.value)
    with pytest.raises(SystemExit) as stopped:
        adapter.command_line(["planet-data"])
    assert stopped.value.code == 1 and "could not be downloaded" in capsys.readouterr().err


@pytest.mark.parametrize("platform", ["linux", "darwin", "win32"])
def test_default_folder_belongs_to_the_user(monkeypatch, tmp_path, platform):
    for name in ("MGALT_STOPS_DATA", "XDG_CACHE_HOME", "LOCALAPPDATA"):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setattr(adapter.download.sys, "platform", platform)
    monkeypatch.setattr(adapter.download.Path, "home", lambda: tmp_path)
    folder = adapter.download.data_folder()
    assert folder.name == "mgalt-stops" and tmp_path in folder.parents


@pytest.mark.parametrize("years, needs_file", [((2025, 2026), False), ((2030, 2031), True), ((1960, 1961), True)])
def test_file_is_only_used_outside_the_tables(mission, monkeypatch, years, needs_file):
    """With the smaller file of the repository in its place."""
    used = []
    monkeypatch.setattr(adapter.problem_module, "planet_file", lambda: used.append(1) or adapter.JPL_FILE)
    m = adapter.set_algorithms(mission("indirect_1"))
    m.config.window_start, m.config.window_end = (datetime(year, 1, 1) for year in years)
    adapter.rebuild(m)
    assert bool(used) == needs_file
    first, last = adapter.ephemeris_dates(m)
    assert first <= m.config.date_span[0] and last >= m.config.date_span[1]
    assert np.isfinite(adapter.evaluate(m, (m.low + m.high) / 2).cost)
