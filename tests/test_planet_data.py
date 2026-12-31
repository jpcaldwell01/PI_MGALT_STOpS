"""The planet files of the package against those of the MATLAB version."""

import subprocess
import sys

import adapter
import pytest


def test_package_holds_the_original_values():
    """All 9 planets and 61 years, bit for bit."""
    script = adapter.REPO_ROOT / "tools" / "convert_planet_data.py"
    done = subprocess.run(
        [sys.executable, script, "--check"], env=adapter.command_environment(), capture_output=True, text=True
    )
    assert done.returncode == 0, done.stderr
    assert "549 yearly files: all values are the same" in done.stdout


@pytest.mark.parametrize("dates", [(2440587.0, 2440600.0), (2462000.0, 2462868.0)])
def test_years_without_planet_data_are_refused(dates):
    with pytest.raises(ValueError, match="no planet data"):
        adapter.planet_table(["Earth"], dates)
