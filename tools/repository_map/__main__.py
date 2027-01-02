"""Makes the map of the repository from the code, docs/model.md and ``content.py``.

    python tools/repository_map

It writes a page to click through, src/mgalt_stops/pages/repository_map.html, which ``mgalt-stops map`` opens, and the
same drawings for GitHub: docs/repository_map.md with its images. CI does this after every push and commits what has
changed. It only needs Python and git.
"""

import json
import sys
from dataclasses import replace
from pathlib import Path

from content import FORMULAS, LEVELS, Block, Frame
from drawing import STYLE, draw
from formulas import to_mathml
from source import PACKAGE, REPOSITORY, describe, document_formulas, package_files

PAGE = f"{PACKAGE}/pages/repository_map.html"
DOCUMENT = "docs/repository_map.md"
IMAGES = "docs/images/map"
ONLINE = "https://github.com/jpcaldwell01/PI_MGALT_STOpS/blob/main/"
NEW_FILES = 7  # in a row
CAPTION = 24  # letters that fit into a block


def main():
    """Write everything, and remove images of levels that are gone. Files that stay the same are not touched."""
    levels = with_new_files(LEVELS)
    written = {PAGE: page(levels), DOCUMENT: document(levels)}
    written |= {f"{IMAGES}/{level.name}.svg": draw(level, captions(level), alone=True) + "\n" for level in levels}
    for name, text in written.items():
        file = REPOSITORY / name
        file.parent.mkdir(parents=True, exist_ok=True)
        if not file.exists() or file.read_text(encoding="utf-8") != text:
            file.write_text(text, encoding="utf-8", newline="\n")
            print(f"Wrote {name}")
    for old in (REPOSITORY / IMAGES).glob("*.svg"):
        if f"{IMAGES}/{old.name}" not in written:
            old.unlink()
            print(f"Removed {IMAGES}/{old.name}")


def with_new_files(levels):
    """The levels, and on the first one those files of the package that nobody has placed yet."""
    placed = {code.partition(":")[0] for level in levels for block in level.blocks for code in block.code}
    new = [file for file in package_files() if file not in placed]
    if not new:
        return levels
    first, top = levels[0], max(block.y for block in levels[0].blocks) + 1.4
    blocks = tuple(
        Block(
            f"new{i}",
            Path(file.removesuffix("/__init__.py")).stem,
            i % NEW_FILES,
            top + 0.9 * (i // NEW_FILES),
            code=(file,),
        )
        for i, file in enumerate(new)
    )
    frame = Frame("new", "New files", -0.45, top - 0.55, NEW_FILES - 0.55, blocks[-1].y + 0.5)
    return (replace(first, blocks=first.blocks + blocks, frames=(*first.frames, frame)), *levels[1:])


def captions(level):
    """The small line in each block: the part of the code that it stands for, or its file."""
    lines = {}
    for block in level.blocks:
        if block.code:
            file, _, name = block.code[0].partition(":")
            text = (name or file.removesuffix("__init__.py")).lstrip("/")
            lines[block.name] = text if len(text) <= CAPTION else text.rpartition("." if name else "/")[2]
    return lines


def parents(levels):
    """The level that leads to each level."""
    found = {levels[0].name: ""}
    for level in levels:
        for block in level.blocks:
            if block.opens and block.kind != "port":
                found.setdefault(block.opens, level.name)
    return found


def formulas_of(block, in_document):
    """The formulas of a block with their explanations."""
    chosen = (FORMULAS[one] if isinstance(one, str) else (in_document[one[0]][one[1]], "") for one in block.formulas)
    return [(to_mathml(latex), note) for latex, note in chosen]


def page(levels):
    """The page to click through, with everything in one file."""
    in_document, above = document_formulas(), parents(levels)
    data = {
        "source": ONLINE,
        "levels": [
            {
                "name": level.name,
                "title": level.title,
                "text": level.text,
                "parent": above[level.name],
                "svg": draw(level, captions(level)),
                "blocks": {
                    block.name: {
                        "label": block.label,
                        "text": block.text,
                        "kind": block.kind,
                        "opens": block.opens,
                        "thesis": block.thesis,
                        "formulas": formulas_of(block, in_document),
                        "code": [file for code in block.code for file in describe(code)],
                    }
                    for block in level.blocks
                },
                "wires": [
                    {"start": wire.start, "end": wire.end, "label": wire.label.replace("\n", " ")}
                    for wire in level.wires
                ],
            }
            for level in levels
        ],
    }
    text = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    template = Path(__file__).with_name("page.html").read_text(encoding="utf-8")
    return template.replace("__DRAWING_STYLE__", STYLE.strip()).replace("__DATA__", text)


def document(levels):
    """The same drawings for GitHub, each with a list of its blocks."""
    above, titles = parents(levels), {level.name: level.title for level in levels}
    parts = [
        "# Map of the repository",
        "<!-- Made by tools/repository_map. Do not change this file: CI writes it again after every push. -->",
        "Every drawing shows one part of the code. Blue blocks have a drawing of their own, grey ones lead to another "
        "part, and those with lines at the sides are data. It is nicer to click through: `mgalt-stops map` opens the "
        "same map in the browser, with the equations and every function.",
        "\n".join(_contents(levels, above, levels[0].name, 0)),
    ]
    for level in levels:
        parts += [f"## {level.title}", level.text]
        if above[level.name]:
            parts.append(f"Part of [{titles[above[level.name]]}](#{_anchor(titles[above[level.name]])}).")
        parts.append(f"![{level.title}](images/map/{level.name}.svg)")
        rows = ["| Block | What it does | Code |", "| --- | --- | --- |"]
        for block in level.blocks:
            if block.kind == "port":
                continue
            name = f"[{block.label}](#{_anchor(titles[block.opens])})" if block.opens else block.label
            text = " ".join(filter(None, (block.text, f"{block.thesis} of the thesis." if block.thesis else "")))
            rows.append(f"| {name} | {text or _first_sentence(block)} | {', '.join(map(_link, block.code))} |")
        parts.append("\n".join(rows))
    return "\n\n".join(parts) + "\n"


def _contents(levels, above, name, depth):
    level = next(level for level in levels if level.name == name)
    lines = [f"{'  ' * depth}- [{level.title}](#{_anchor(level.title)})"]
    for other in levels:
        if above[other.name] == name:
            lines += _contents(levels, above, other.name, depth + 1)
    return lines


def _first_sentence(block):
    file = describe(block.code[0])[0]
    text = file["text"] or file["parts"][0]["text"]
    return text.split(". ")[0].rstrip(".:") + "."


def _link(code):
    if code.startswith("/"):
        return f"[{code[1:]}](..{code})"
    file, _, name = code.partition(":")
    line = f"#L{describe(code)[0]['parts'][0]['line']}" if name else ""
    return f"[{name or file}](../{PACKAGE}/{file}{line})"


def _anchor(title):
    """The address that GitHub gives to a title."""
    return "".join(letter for letter in title.lower() if letter.isalnum() or letter in " -_").replace(" ", "-")


if __name__ == "__main__":
    sys.exit(main())
