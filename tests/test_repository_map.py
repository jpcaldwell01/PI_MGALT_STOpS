"""The map of the repository: it fits the code, its drawings are readable, and its command works."""

import json
import re
import sys
from itertools import combinations
from xml.etree import ElementTree

import adapter
import pytest

TOOL = adapter.REPO_ROOT / "tools" / "repository_map"


@pytest.fixture(scope="module")
def tool():
    """The modules of the tool. They import each other by their short names, as when Python runs the folder."""
    sys.path.insert(0, str(TOOL))
    try:
        import content
        import drawing
        import formulas
        import source

        main = {"__name__": "repository_map", "__file__": str(TOOL / "__main__.py")}
        exec(compile((TOOL / "__main__.py").read_text(encoding="utf-8"), "__main__.py", "exec"), main)
        yield {**vars(content), **vars(drawing), **vars(formulas), **vars(source), **main}
    finally:
        sys.path.remove(str(TOOL))
        for name in ("content", "drawing", "formulas", "source"):
            sys.modules.pop(name, None)


def data_of(page):
    return json.loads(re.search(r'<script id="data" type="application/json">(.*?)</script>', page, re.DOTALL)[1])


# ---- It fits the code ---------------------------------------------------------------------- #


def test_everything_that_the_map_names_is_in_the_code(tool):
    missing = []
    for level in tool["LEVELS"]:
        for block in level.blocks:
            for code in block.code:
                try:
                    tool["describe"](code)
                except LookupError as error:
                    missing.append(f"{level.name}, {block.label}: {error}")
    assert not missing, "change tools/repository_map/content.py"


def test_levels_wires_and_formulas_exist(tool):
    levels, in_document = {level.name for level in tool["LEVELS"]}, tool["document_formulas"]()
    for level in tool["LEVELS"]:
        names = {block.name for block in level.blocks} | {frame.name for frame in level.frames}
        assert len(names) == len(level.blocks) + len(level.frames)
        assert {end for wire in level.wires for end in (wire.start, wire.end)} <= names
        for block in level.blocks:
            assert not block.opens or block.opens in levels
            assert all("<math" in math for math, _ in tool["formulas_of"](block, in_document))
    assert set(tool["parents"](tool["LEVELS"])) == levels  # a click leads to each of them


def test_new_files_are_added_by_themselves(tool, monkeypatch):
    files = [*tool["package_files"](), "islands/brand_new.py"]
    monkeypatch.setitem(tool["with_new_files"].__globals__, "package_files", lambda: files)
    first = tool["with_new_files"](tool["LEVELS"])[0]
    assert [block.label for block in first.blocks if block.name.startswith("new")] == ["brand_new"]
    assert first.frames[-1].label == "New files"


def test_page_holds_all_levels_and_nothing_from_outside(tool):
    page = tool["page"](tool["LEVELS"])
    data = data_of(page)
    assert [level["name"] for level in data["levels"]] == [level.name for level in tool["LEVELS"]]
    flyby = next(level for level in data["levels"] if level["name"] == "solver")["blocks"]["flyby"]
    assert flyby["code"][0]["parts"][0]["text"].startswith("Heliocentric velocity after a flyby")
    assert not re.search(r'(src|href)="https?:', page) and "@import" not in page


def test_document_links_lead_to_files_and_titles(tool):
    text = tool["document"](tool["LEVELS"])
    titles = {tool["_anchor"](title) for title in re.findall(r"^## (.+)$", text, re.MULTILINE)}
    links = re.findall(r"\]\(([^)]+)\)", text)
    assert {link[1:] for link in links if link.startswith("#")} <= titles
    files = {link.partition("#")[0] for link in links if link.startswith("../")}
    assert files and all((adapter.REPO_ROOT / "docs" / file).exists() for file in files)


# ---- Its drawings are readable ------------------------------------------------------------- #


def test_nothing_covers_anything_else(tool):
    Box, problems = tool["Box"], []
    for level in tool["LEVELS"]:
        layout = tool["Layout"](level)
        for (one, box), (other, other_box) in combinations(layout.boxes.items(), 2):
            if box.overlaps(other_box, 8):
                problems.append(f"{level.name}: {one} and {other}")
        for line in layout.lines:
            ends = (line.wire.start, line.wire.end)
            for name, box in layout.boxes.items():
                if line.label and line.label.overlaps(box):
                    problems.append(f"{level.name}: label of {ends} on {name}")
            for (x1, y1), (x2, y2) in zip(line.points, line.points[1:], strict=False):
                part = Box((x1 + x2) / 2, (y1 + y2) / 2, abs(x1 - x2), abs(y1 - y2))
                for name, box in layout.boxes.items():
                    if part.overlaps(box, -2 if name in ends else 4):
                        problems.append(f"{level.name}: wire {ends} through {name}")
                for other in layout.lines:
                    if other is not line and other.label and part.overlaps(other.label, -1):
                        problems.append(f"{level.name}: wire {ends} through a label")
        for one, other in combinations((line for line in layout.lines if line.label), 2):
            if one.label.overlaps(other.label):
                problems.append(f"{level.name}: labels {one.wire.label} and {other.wire.label}")
    assert not problems


def test_names_fit_into_their_blocks(tool):
    for level in tool["LEVELS"]:
        for name, text in tool["captions"](level).items():
            assert len(text) <= tool["CAPTION"], (level.name, name, text)
        assert all(len(block.label) <= 21 for block in level.blocks)


def test_drawings_are_valid_svg(tool):
    for level in tool["LEVELS"]:
        drawing = ElementTree.fromstring(tool["draw"](level, tool["captions"](level), alone=True))
        assert len(drawing.findall(".//*[@data-block]")) == len(level.blocks)


@pytest.mark.parametrize(
    "latex, parts",
    [
        (r"\frac{v}{r}", ["<mfrac>", ">v</mi>", ">r</mi>"]),
        (r"\tau_r^2", ["<msubsup>", "τ", "<mn>2</mn>"]),
        (r"\sum_{legs}", ["<munder>", ">legs</mi>"]),
        (r"\left[a < b\right]", ["<mo>[</mo>", "&lt;", "<mo>]</mo>"]),
    ],
)
def test_formulas_become_mathml(tool, latex, parts):
    math = tool["to_mathml"](latex)
    ElementTree.fromstring(math)
    assert all(part in math for part in parts)


@pytest.mark.parametrize("latex", [r"\unknown{x}", r"\frac{a}", r"\sqrt{a"])
def test_formulas_that_it_does_not_know_are_errors(tool, latex):
    with pytest.raises(ValueError, match="formula"):
        tool["to_mathml"](latex)


# ---- Its command --------------------------------------------------------------------------- #


def test_command_opens_the_map(tmp_path, monkeypatch, capsys):
    opened = []
    monkeypatch.setattr(adapter.cli, "open_page", lambda file: opened.append(file) or True)
    adapter.command_line(["map"])
    assert data_of(opened[0].read_text(encoding="utf-8"))["levels"]
    adapter.command_line(["map", str(tmp_path / "map.html")])
    assert opened[1].read_bytes() == opened[0].read_bytes()
    assert f"Opened {tmp_path / 'map.html'}" in capsys.readouterr().out


def test_command_works_without_a_display(monkeypatch, capsys):
    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.delenv("DISPLAY", raising=False)
    monkeypatch.delenv("WAYLAND_DISPLAY", raising=False)
    monkeypatch.setattr("webbrowser.open", lambda *_: pytest.fail("it opened a browser"))
    adapter.command_line(["map"])
    assert "Open this file in a browser" in capsys.readouterr().out


def test_command_explains_where_it_cannot_write(tmp_path, capsys):
    with pytest.raises(SystemExit):
        adapter.command_line(["map", str(tmp_path / "nowhere" / "map.html")])
    assert "cannot write" in capsys.readouterr().err
