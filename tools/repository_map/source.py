"""Reads what the map tells about the code from the code itself: descriptions, functions, and their lines."""

import ast
import re
import subprocess
from functools import cache
from pathlib import Path

REPOSITORY = Path(__file__).parents[2]
PACKAGE = "src/mgalt_stops"
TITLES = {".md": r"^# (.+)", ".yml": r"^name: (.+)"}  # where files that are not in Python say what they are


def package_files() -> list[str]:
    """All Python files of the package."""
    folder = REPOSITORY / PACKAGE
    return sorted(path.relative_to(folder).as_posix() for path in folder.rglob("*.py"))


def describe(code: str) -> list[dict]:
    """What the map shows for one entry of ``Block.code``: each file with its description and its parts.

    Raises LookupError if the code does not have it any more.
    """
    if code.startswith("/"):
        return [_any_file(path) for path in _files_in(code[1:])]
    file, _, name = code.partition(":")
    text, parts, _ = _python_file(f"{PACKAGE}/{file}")
    if not name:
        shown = [part for part in parts if "." not in part["name"] and not part["name"].startswith("_")]
        return [{"path": f"{PACKAGE}/{file}", "text": text, "parts": shown}]
    found = [part for part in parts if part["name"] == name]
    if not found:
        raise LookupError(f"{file} has no {name}")
    return [{"path": f"{PACKAGE}/{file}", "text": "", "parts": found}]


def document_formulas() -> dict[str, list[str]]:
    """The formulas of docs/model.md by section. Several in one line, apart by ``\\qquad``, stay together."""
    sections = re.split(r"^## (.+)$", (REPOSITORY / "docs/model.md").read_text(encoding="utf-8"), flags=re.MULTILINE)
    return {
        title: [" ".join(formula.split()) for formula in re.findall(r"```math\n(.*?)```", text, re.DOTALL)]
        for title, text in zip(sections[1::2], sections[2::2], strict=True)
    }


@cache
def _python_file(path):
    """Description of a file, and its functions, classes and methods."""
    file = REPOSITORY / path
    if not file.is_file():
        raise LookupError(f"there is no {path}")
    tree = ast.parse(file.read_text(encoding="utf-8"))
    parts = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef | ast.ClassDef):
            parts.append(_part(node))
            if isinstance(node, ast.ClassDef):
                parts += [_part(method, f"{node.name}.") for method in node.body if isinstance(method, ast.FunctionDef)]
    return _first_paragraph(tree), parts, tree


def _part(node, owner=""):
    return {"name": owner + node.name, "line": node.lineno, "text": _first_paragraph(node)}


def _first_paragraph(node):
    return " ".join((ast.get_docstring(node) or "").split("\n\n")[0].split())


def _files_in(folder):
    """Files of a folder that git knows, or would take, so that nothing private can get into the map."""
    command = ["git", "-C", REPOSITORY, "ls-files", "--cached", "--others", "--exclude-standard", "--", folder]
    names = subprocess.run(command, capture_output=True, text=True, check=True).stdout.splitlines()
    wanted = [name for name in names if Path(name).suffix in (".py", *TITLES) and "__init__" not in name]
    if not wanted:
        raise LookupError(f"there is nothing in {folder}")
    return sorted(wanted)


def _any_file(path):
    file = REPOSITORY / path
    if file.suffix == ".py":
        return {"path": path, "text": _python_file(path)[0], "parts": []}
    title = re.search(TITLES[file.suffix], file.read_text(encoding="utf-8"), re.MULTILINE)
    return {"path": path, "text": title[1] if title else "", "parts": []}
