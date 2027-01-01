"""The stored values that the solvers and helpers must reproduce, and which of them count after a bug fix."""

import json
from pathlib import Path

HERE = Path(__file__).parent / "reference"
TRAJECTORIES = json.loads((HERE / "trajectories.json").read_text())["missions"]
HELPERS = json.loads((HERE / "helpers.json").read_text())
OCTAVE = json.loads((HERE / "octave" / "results.json").read_text())  # from the original MATLAB files

# The sets of values in the reference files. "baseline", or "expected" for the helpers, is the
# original code. Each later one is the original code with one more bug corrected, stored for the
# members that the bug affects (see reference/README.md). Add one in the commit that fixes a bug,
# not for any other reason.
VARIANTS = (
    "expected",
    "baseline",
    "orbit3d_fixed",
    "last_leg_mass_fixed",
    "costates_fixed",
    "angle_wrapped",
    "soi_radius_fixed",
    "sun_centred",
    "flyby_vector",
    "arrival_mass",
    "feasible_angle",
    "exact_pi",
)


def current(entry):
    """The values the code must match: those of the last bug fix that affects the entry."""
    return entry[next(name for name in reversed(VARIANTS) if name in entry)]
