"""Turns the LaTeX of our formulas into MathML, which browsers can show without any library.

It knows what docs/model.md and the map use, and raises an error for everything else.
"""

import html
import re

TOKEN = re.compile(r"\\[a-zA-Z]+|\\.|[0-9]+(?:\.[0-9]+)?|[^\s]")
GREEK = {
    **dict(zip("alpha beta delta theta lambda mu phi tau varepsilon sigma".split(), "αβδθλμφτεσ", strict=True)),
    "Delta": "Δ",
}
SYMBOLS = {"cdot": "·", "sum": "∑", "infty": "∞", "approx": "≈", "sim": "~", "leftarrow": "←", "le": "≤"}
NAMES = ("sin", "cos", "arcsin", "min")  # functions, written upright
SPACES = {",": "0.17em", "quad": "1em", "qquad": "2em"}


def to_mathml(latex: str) -> str:
    """A formula as an element ``math``."""
    parser = _Parser(latex)
    content = parser.row(None)
    return f'<math display="block" alttext="{html.escape(latex)}">{content}</math>'


class _Parser:
    def __init__(self, latex):
        self.tokens, self.place = TOKEN.findall(latex), 0

    def peek(self):
        return self.tokens[self.place] if self.place < len(self.tokens) else None

    def next(self):
        token = self.peek()
        if token is None:
            raise ValueError("the formula ends too early")
        self.place += 1
        return token

    def row(self, end):
        """Everything up to the token ``end``, which it takes too."""
        parts = []
        while self.peek() != end:
            parts.append(self.with_scripts())
        if end is not None:
            self.next()
        return f"<mrow>{''.join(parts)}</mrow>"

    def with_scripts(self):
        """A symbol with what stands below and above it."""
        is_sum = self.peek() == "\\sum"
        base, below, above = self.atom(), None, None
        while self.peek() in ("_", "^"):
            if self.next() == "_":
                below = self.group(words=True)
            else:
                above = self.group()
        kind = ("munder", "mover", "munderover") if is_sum else ("msub", "msup", "msubsup")
        if below and above:
            return f"<{kind[2]}>{base}{below}{above}</{kind[2]}>"
        if below or above:
            tag = kind[0] if below else kind[1]
            return f"<{tag}>{base}{below or above}</{tag}>"
        return base

    def group(self, words=False):
        """What is in braces, or a single symbol. ``words`` shows several letters as one upright word."""
        if self.peek() != "{":
            return self.atom()
        self.next()
        if words:
            text = []
            while self.peek() != "}" and re.fullmatch("[a-zA-Z]", self.peek() or ""):
                text.append(self.next())
            if self.peek() == "}" and len(text) > 1:
                self.next()
                return f'<mi mathvariant="normal">{"".join(text)}</mi>'
            self.place -= len(text)
        return self.row("}")

    def atom(self):
        token = self.next()
        if token == "{":
            return self.row("}")
        if not token.startswith("\\"):
            return self._plain(token)
        name = token[1:]
        if name in GREEK:
            return _letter(GREEK[name], slanted=name != "Delta")
        if name in SYMBOLS:
            return f"<mo>{SYMBOLS[name]}</mo>"
        if name in NAMES:
            return f'<mspace width="0.17em"/><mi>{name}</mi><mspace width="0.17em"/>'
        if name in SPACES:
            return f'<mspace width="{SPACES[name]}"/>'
        if name == "frac":
            return f"<mfrac>{self.group()}{self.group()}</mfrac>"
        if name == "sqrt":
            return f"<msqrt>{self.group()}</msqrt>"
        if name == "dot":
            return f'<mover accent="true">{self.group()}<mo>˙</mo></mover>'
        if name == "mathbf":
            return f'<mi mathvariant="normal" style="font-weight:bold">{self._letters()}</mi>'
        if name == "left":
            opening = self.next()
            inside = self.row("\\right")
            return f"<mrow><mo>{opening}</mo>{inside}<mo>{self.next()}</mo></mrow>"
        raise ValueError(f"unknown command in a formula: {token}")

    def _letters(self):
        if self.peek() != "{":
            return self.next()
        self.next()
        text = ""
        while (token := self.next()) != "}":
            text += token
        return text

    @staticmethod
    def _plain(token):
        if token[0].isdigit():
            return f"<mn>{token}</mn>"
        if token.isalpha():
            return _letter(token)
        if token in "()[]|":
            return f'<mo stretchy="false">{token}</mo>'
        return f"<mo>{html.escape({'-': '−', '*': '∗'}.get(token, token))}</mo>"


def _letter(letter, slanted=True):
    """Slanted by style and not as a mathematical letter, which many fonts do not have."""
    return f'<mi mathvariant="normal" style="font-style:{"italic" if slanted else "normal"}">{letter}</mi>'
