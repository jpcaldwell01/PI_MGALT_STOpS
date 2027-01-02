"""Places blocks, wires and labels, and draws a level as SVG. The page and the images in docs use the same drawings."""

import html
from dataclasses import dataclass

COLUMN, ROW = 264, 116  # between the middles of blocks
WIDTH, HEIGHT = 180, 66  # of a block
PORT_HEIGHT = 38
MARGIN = 26
CORNER = 7  # radius where a wire turns
SNAP = 16  # wires with ends that are this close in height become straight
LETTER, LINE = 6.5, 15  # size of the letters of a label, a little too large

STYLE = """
text{font-family:-apple-system,"Segoe UI",Roboto,"Helvetica Neue",Arial,sans-serif;fill:#191919}
.box{fill:#fff;stroke:#191919;stroke-width:1.3}
.opens .box{fill:#eaf3fe;stroke:#127eee}
.port .box{fill:#f1f1f1;stroke:#8a8a8a}
.folder .box{fill:#fbf8ee;stroke:#a58a2c}
.name{font-size:15.5px;font-weight:600;text-anchor:middle}
.port .name{font-weight:500;font-size:14px;fill:#444}
.file{font-size:11.5px;text-anchor:middle;fill:#666;font-family:ui-monospace,Menlo,Consolas,monospace}
.plus{stroke:#127eee;stroke-width:1.4;fill:none}
.side{stroke:#191919;stroke-width:1.3}
.wire path{fill:none;stroke:#555;stroke-width:1.5}
.wire .head{fill:#555;stroke:none}
.wire text{font-size:13px;fill:#333;text-anchor:middle}
.wire text{paint-order:stroke;stroke:#fff;stroke-width:4px;stroke-linejoin:round}
.frame rect{fill:#f8f9fb;stroke:#9aa3ad;stroke-width:1.2;stroke-dasharray:6 4}
.frame text{font-size:13px;fill:#555;font-weight:600}
"""


@dataclass(frozen=True)
class Box:
    """A rectangle by its middle and its size."""

    x: float
    y: float
    width: float
    height: float

    def side(self, side, share=0.5):
        """A point on a side: r, l, t or b. ``share`` counts from the left or from the top."""
        left, top = self.x - self.width / 2, self.y - self.height / 2
        if side in "rl":
            return left + self.width * (side == "r"), top + share * self.height
        return left + share * self.width, top + self.height * (side == "b")

    def overlaps(self, other, distance=0):
        """Whether two boxes are closer than ``distance``."""
        return (
            abs(self.x - other.x) < (self.width + other.width) / 2 + distance
            and abs(self.y - other.y) < (self.height + other.height) / 2 + distance
        )


@dataclass(frozen=True)
class Line:
    """A wire with its corners, and the box of its label, if it has one."""

    wire: object
    points: list
    label: Box | None


class Layout:
    """Where everything of a level is, in pixels."""

    def __init__(self, level):
        self.level = level
        self.boxes = {
            block.name: Box(block.x * COLUMN, block.y * ROW, WIDTH, PORT_HEIGHT if block.kind == "port" else HEIGHT)
            for block in level.blocks
        }
        self.frames = {}
        for frame in level.frames:
            left, right, top, bottom = frame.left * COLUMN, frame.right * COLUMN, frame.top * ROW, frame.bottom * ROW
            self.frames[frame.name] = Box((left + right) / 2, (top + bottom) / 2, right - left, bottom - top)
        ends = self._ends()
        self.lines = [self._line(wire, *ends[i]) for i, wire in enumerate(level.wires)]

    def box(self, name):
        """The box of a block or a frame."""
        return self.boxes.get(name) or self.frames[name]

    @property
    def view(self):
        """Left, top, width and height of the drawing."""
        boxes = [*self.boxes.values(), *self.frames.values(), *(line.label for line in self.lines if line.label)]
        corners = [point for line in self.lines for point in line.points]
        corners += [(box.x + s * box.width / 2, box.y + s * box.height / 2) for box in boxes for s in (-1, 1)]
        x, y = zip(*corners, strict=True)
        left, top = min(x) - MARGIN, min(y) - MARGIN
        return left, top, max(x) + MARGIN - left, max(y) + MARGIN - top

    def _ends(self):
        """Where each wire starts and ends. Those on one side of a block share it, in the order of their targets."""
        sides = {}
        for i, wire in enumerate(self.level.wires):
            for end, (name, side, other) in enumerate(
                ((wire.start, wire.way[0], wire.end), (wire.end, wire.way[1], wire.start))
            ):
                target = self.box(other)
                sides.setdefault((name, side), []).append((target.y if side in "rl" else target.x, i, end))
        ends, crowd = [[None, None] for _ in self.level.wires], {}
        for (name, side), wires in sides.items():
            for place, (_, i, end) in enumerate(sorted(wires), 1):
                ends[i][end] = self.box(name).side(side, place / (len(wires) + 1))
                crowd[i, end] = len(wires)
        for i, wire in enumerate(self.level.wires):
            for end, name in enumerate((wire.start, wire.end)):
                if name in self.frames and wire.way[0] != wire.way[1]:  # there is room, so the wire goes straight
                    (x, y), (other_x, other_y) = ends[i][end], ends[i][1 - end]
                    ends[i][end] = (x, other_y) if wire.way[end] in "rl" else (other_x, y)
        for i, wire in enumerate(self.level.wires):
            axis = 1 if wire.way in ("rl", "lr") else 0 if wire.way in ("bt", "tb") else None
            if axis is None or abs(ends[i][0][axis] - ends[i][1][axis]) > SNAP:
                continue
            moved = 0 if crowd[i, 0] <= crowd[i, 1] else 1
            point = list(ends[i][moved])
            point[axis] = ends[i][1 - moved][axis]
            ends[i][moved] = tuple(point)
        return ends

    def _line(self, wire, start, end):
        (x1, y1), (x2, y2), way = start, end, wire.way
        if way[0] == way[1]:  # out and in on the same side
            reach = wire.bend or 30
            if way[0] in "rl":
                x = max(x1, x2) + reach if way[0] == "r" else min(x1, x2) - reach
                points = [start, (x, y1), (x, y2), end]
            else:
                y = max(y1, y2) + reach if way[0] == "b" else min(y1, y2) - reach
                points = [start, (x1, y), (x2, y), end]
        elif way[0] in "rl" and way[1] in "rl":
            x = x1 + (0.5 if wire.bend is None else wire.bend) * (x2 - x1)
            points = [start, end] if y1 == y2 else [start, (x, y1), (x, y2), end]
        elif way[0] in "tb" and way[1] in "tb":
            y = y1 + (0.5 if wire.bend is None else wire.bend) * (y2 - y1)
            points = [start, end] if x1 == x2 else [start, (x1, y), (x2, y), end]
        else:
            points = [start, (x2, y1) if way[0] in "rl" else (x1, y2), end]
        return Line(wire, points, self._label(wire, points))

    @staticmethod
    def _label(wire, points):
        if not wire.label:
            return None
        lines = wire.label.split("\n")
        width, height = LETTER * max(map(len, lines)), LINE * len(lines)
        pairs = list(zip(points, points[1:], strict=False))
        (x1, y1), (x2, y2) = max(pairs, key=lambda pair: abs(pair[0][0] - pair[1][0]) + abs(pair[0][1] - pair[1][1]))
        x, y = x1 + wire.place * (x2 - x1), y1 + wire.place * (y2 - y1)
        if y1 == y2:
            return Box(x, y - height / 2 - 4, width, height)
        # Beside a wire down on its left, and beside one up on its right, so that a pair of them has its labels outside
        return Box(x + (width / 2 + 7) * (1 if y2 < y1 else -1), y, width, height)


def draw(level, files, alone=False) -> str:
    """A level as SVG. ``files`` are the lines below the names of its blocks. ``alone``: as a file of its own."""
    layout = Layout(level)
    view = " ".join(f"{number:.0f}" for number in layout.view)
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{view}" role="img" aria-label="{_safe(level.title)}">']
    if alone:
        left, top, width, height = layout.view
        parts.append(f"<style>{STYLE}</style>")
        parts.append(f'<rect x="{left:.0f}" y="{top:.0f}" width="{width:.0f}" height="{height:.0f}" fill="#fff"/>')
    for frame in level.frames:
        box = layout.frames[frame.name]
        left, top = box.x - box.width / 2, box.y - box.height / 2
        parts.append(
            f'<g class="frame"><rect x="{left:.1f}" y="{top:.1f}" '
            f'width="{box.width:.1f}" height="{box.height:.1f}" rx="8"/>'
            f'<text x="{left + 12:.1f}" y="{top + 17:.1f}">{_safe(frame.label)}</text></g>'
        )
    parts += [_wire(line, i) for i, line in enumerate(layout.lines)]
    parts += [_block(block, layout.boxes[block.name], files.get(block.name, "")) for block in level.blocks]
    return "\n".join([*parts, "</svg>"])


def _block(block, box, file):
    left, top = box.x - box.width / 2, box.y - box.height / 2
    opens = " opens" if block.opens and block.kind != "port" else ""
    parts = [
        f'<g class="block {block.kind}{opens}" data-block="{block.name}">',
        f'<rect class="box" x="{left:.1f}" y="{top:.1f}" width="{box.width}" height="{box.height}" '
        f'rx="{box.height / 2 if block.kind == "port" else 4}"/>',
    ]
    if block.kind == "store":  # two lines at the sides, as for data in flow charts
        parts += [
            f'<line class="side" x1="{x:.1f}" x2="{x:.1f}" y1="{top:.1f}" y2="{top + box.height:.1f}"/>'
            for x in (left + 7, left + box.width - 7)
        ]
    middle = box.y - 3 if file else box.y + 5
    parts.append(f'<text class="name" x="{box.x:.1f}" y="{middle:.1f}">{_safe(block.label)}</text>')
    if file:
        parts.append(f'<text class="file" x="{box.x:.1f}" y="{box.y + 16:.1f}">{_safe(file)}</text>')
    if opens:
        x, y = left + box.width - 15, top + 6
        parts.append(f'<path class="plus" d="M{x:.1f} {y:.1f}h9v9h-9zm4.5 2v5m-2.5-2.5h5"/>')
    return "".join([*parts, "</g>"])


def _wire(line, number):
    points = line.points
    path = f"M{points[0][0]:.1f} {points[0][1]:.1f}"
    for before, corner, after in zip(points, points[1:], points[2:], strict=False):
        start, end = _towards(corner, before), _towards(corner, after)
        path += f"L{start[0]:.1f} {start[1]:.1f}Q{corner[0]:.1f} {corner[1]:.1f} {end[0]:.1f} {end[1]:.1f}"
    (x, y), before = points[-1], points[-2]
    dx, dy = (x > before[0]) - (x < before[0]), (y > before[1]) - (y < before[1])
    path += f"L{x - 7 * dx:.1f} {y - 7 * dy:.1f}"
    head = f"M{x:.1f} {y:.1f}L{x - 9 * dx - 4.5 * dy:.1f} {y - 9 * dy - 4.5 * dx:.1f}"
    head += f"L{x - 9 * dx + 4.5 * dy:.1f} {y - 9 * dy + 4.5 * dx:.1f}Z"
    text = ""
    if line.label:
        box, lines = line.label, line.wire.label.split("\n")
        text = "".join(
            f'<text x="{box.x:.1f}" y="{box.y - box.height / 2 + LINE * (i + 1) - 3:.1f}">{_safe(words)}</text>'
            for i, words in enumerate(lines)
        )
    return f'<g class="wire" data-wire="{number}"><path d="{path}"/><path class="head" d="{head}"/>{text}</g>'


def _towards(corner, point):
    """A point a little way from a corner, where its curve begins."""
    dx, dy = point[0] - corner[0], point[1] - corner[1]
    length = abs(dx) + abs(dy)
    share = min(CORNER, length / 2) / length if length else 0
    return corner[0] + share * dx, corner[1] + share * dy


def _safe(text):
    return html.escape(text)
