import json
from pathlib import Path

HERE = Path(__file__).parent / "reference"
TRAJECTORIES = json.loads((HERE / "trajectories.json").read_text())["missions"]
HELPERS = json.loads((HERE / "helpers.json").read_text())
