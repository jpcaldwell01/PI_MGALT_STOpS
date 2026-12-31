"""The command for all standard benchmarks: what it records, and that its tables can be made from the file."""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1] / "benchmarks" / "standard"))

import earth_mars_jupiter  # noqa: E402
import run  # noqa: E402


def test_a_record_holds_what_a_comparison_needs(tmp_path, monkeypatch, capsys):
    file = tmp_path / "results.json"
    monkeypatch.setattr(sys, "argv", ["run.py", "quick", "--only", "transfers", "flybys", "--output", str(file)])
    run.main()
    record = json.loads(file.read_text(encoding="utf-8"))
    assert {"level", "package", "commit", "machine", "seeds", "seconds"} <= record.keys()
    assert record["machine"]["processor"] and record["machine"]["logical_cores"]
    assert list(record["results"]) == ["transfers", "flybys"]

    printed = capsys.readouterr().out
    assert "80 fastest transfers" in printed
    monkeypatch.setattr(sys, "argv", ["run.py", "--report", str(file)])
    run.main()
    assert printed.endswith(capsys.readouterr().out)


def test_missions_of_the_benchmark_differ_only_in_the_mass_flow():
    direct, follows = (
        earth_mars_jupiter.build("direct", "LONG"),
        earth_mars_jupiter.build("direct, flow follows thrust", "LONG"),
    )
    assert direct.thrust.mass_flow_method == "constant"
    assert follows.thrust.mass_flow_method == "equation"
    assert abs(follows.thrust.full_mass_flow / direct.thrust.full_mass_flow - 1) < 0.001
    follows.thrust = direct.thrust
    assert follows == direct
