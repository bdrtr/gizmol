#!/usr/bin/env python3
"""Draws app/src/symbols.ttf: the signs gizmol writes that many fonts have not, the arrows, ≤ and ≥, the
circles of its lists and the tick of its menus.

    pip install fonttools && python3 packaging/symbols.py

The program carries it, and takes from it what the font it writes with lacks: in a browser that is the
engine's Noto Sans, which has none of them. They are drawn here from lines and circles, so that they are
gizmol's own. A sign more is a line more in SIGNS, and in the test beside `SYMBOLS` in app/src/main.rs.
"""

import math
import pathlib

from fontTools.fontBuilder import FontBuilder
from fontTools.pens.ttGlyphPen import TTGlyphPen

# In thousandths of the letters' height, as the fonts they stand among: a line's width, and the height
# of a small letter's middle, about which the signs are.
LINE = 70
MIDDLE = 340
WROTE = pathlib.Path(__file__).parent.parent / "app/src/symbols.ttf"


def line(*points):
    """The outlines of a line LINE wide through the points, its corners round."""
    outlines = [circle(x, y, LINE / 2) for x, y in points[1:-1]]
    for (ax, ay), (bx, by) in zip(points, points[1:]):
        far = math.hypot(bx - ax, by - ay)
        x, y = (by - ay) / far * LINE / 2, -(bx - ax) / far * LINE / 2
        outlines.append([(ax + x, ay + y), (ax - x, ay - y), (bx - x, by - y), (bx + x, by + y)])
    return outlines


def circle(x, y, radius, steps=48):
    """A circle's outline, clockwise as what is filled is."""
    turns = [-2 * math.pi * k / steps for k in range(steps)]
    return [(x + radius * math.cos(t), y + radius * math.sin(t)) for t in turns]


def arrow(dx, dy):
    """An arrow that points to (dx, dy), as long whichever way."""
    at = lambda along, aside: (400 + along * dx - aside * dy, MIDDLE + along * dy + aside * dx)
    return line(at(-290, 0), at(270, 0)) + line(at(90, 190), at(280, 0), at(90, -190))


def compared(way):
    """≤ with 1, ≥ with -1."""
    at = lambda x: 286 + way * x
    return line((at(200), 600), (at(-190), 400), (at(200), 200)) + line((86, 70), (486, 70))


# Each sign's name, its outlines and how much room it has.
SIGNS = {
    "←": ("arrowleft", arrow(-1, 0), 800),
    "↑": ("arrowup", arrow(0, 1), 800),
    "→": ("arrowright", arrow(1, 0), 800),
    "↓": ("arrowdown", arrow(0, -1), 800),
    "≤": ("lessequal", compared(1), 572),
    "≥": ("greaterequal", compared(-1), 572),
    "○": ("circle", [circle(400, MIDDLE, 270), circle(400, MIDDLE, 270 - LINE)[::-1]], 800),
    "●": ("disc", [circle(400, MIDDLE, 270)], 800),
    "✓": ("check", line((130, 330), (310, 120), (670, 640)), 800),
}


def drawn(outlines):
    """The glyph of some outlines."""
    pen = TTGlyphPen(None)
    for outline in outlines:
        points = [(round(x), round(y)) for x, y in outline]
        pen.moveTo(points[0])
        for point in points[1:]:
            pen.lineTo(point)
        pen.closePath()
    return pen.glyph()


def main():
    font = FontBuilder(1000, isTTF=True)
    font.setupGlyphOrder([".notdef"] + [name for name, _, _ in SIGNS.values()])
    font.setupCharacterMap({ord(sign): name for sign, (name, _, _) in SIGNS.items()})
    glyphs = {".notdef": drawn([])}
    glyphs.update({name: drawn(outlines) for name, outlines, _ in SIGNS.values()})
    font.setupGlyf(glyphs)
    left = {name: getattr(glyph, "xMin", 0) for name, glyph in glyphs.items()}
    room = {".notdef": 500} | {name: width for name, _, width in SIGNS.values()}
    font.setupHorizontalMetrics({name: (room[name], left[name]) for name in glyphs})
    font.setupHorizontalHeader(ascent=1069, descent=-293)
    font.setupNameTable({"familyName": "gizmol symbols", "styleName": "Regular"})
    font.setupOS2(sTypoAscender=1069, sTypoDescender=-293, usWinAscent=1069, usWinDescent=293)
    font.setupPost()
    # (the same bytes whenever it is drawn)
    font.updateHead(created=0, modified=0)
    font.font.recalcTimestamp = False
    font.save(WROTE)


if __name__ == "__main__":
    main()
