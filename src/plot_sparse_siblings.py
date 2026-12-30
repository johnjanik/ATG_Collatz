"""Figures for the sparse sibling note, calculated from the integer tables."""

from fractions import Fraction
from functools import cache
from math import comb

import sparse_siblings as ss
from plot_continuation_summary import (
    GREEN,
    HAIR,
    INK,
    MUTED,
    RUST,
    WIDTH,
    Canvas,
    line,
    rect,
    text,
)


@cache
def fair(z):
    return Fraction(sum(comb(z, j) for j in range(13 * z // 25 + 1, z + 1)), 1 << z)


def benchmark(rows):
    n = sum(x["cells"] * x["z"] for x in rows)
    observed = Fraction(sum(x["marked"] * x["z"] for x in rows), n)
    control = sum(x["z"] * x["cells"] * fair(x["z"]) for x in rows) / n
    return observed, control


def crosses(c):
    c.setPageSize((WIDTH, 158))
    data = [x for x in ss.load("blocks") if x["m"] == 38]
    text(c, 1, 144, "Cross term as a percentage of local energy", 10, INK, True)
    for t in range(-30, 31, 15):
        y = 77 + t * 1.63
        line(c, 36, y, WIDTH - 4, y, HAIR if t else MUTED, 0.6)
        text(c, 31, y - 3, str(t), 8, MUTED, align="right")
    for b in data:
        x = 66 + 54 * b["block"]
        value = 163 * b["cross"] / b["L"]
        rect(
            c,
            x - 14,
            min(77, 77 + value),
            28,
            abs(value),
            GREEN if value >= 0 else RUST,
        )
        text(c, x, 6, b["block"], 8, INK, True, align="center")
    text(c, 1, 6, "Block", 8, INK, True)
    c.showPage()


def sizes(c):
    c.setPageSize((WIDTH, 159))
    rows = ss.load("sizes")
    for m in ss.SHELLS:
        o, p = benchmark([x for x in rows if x["m"] == m])
        print(m, float(o), float(p), float(o - p))
    rows = [x for x in rows if x["m"] == 38]
    for x, col, name in (
        (5, GREEN, "Observed"),
        (116, RUST, "Fair votes at the same sizes"),
    ):
        rect(c, x, 143, 9, 9, col)
        text(c, x + 14, 144, name, 9, col, True)
    for t in (0, 10, 20, 30, 40, 50):
        y = 23 + 2 * t
        line(c, 36, y, WIDTH - 4, y)
        text(c, 31, y - 3, t, 8, MUTED, align="right")
    for i in range(10):
        a = 1 << i
        x = 60 + i * 43
        o, p = benchmark([v for v in rows if a <= v["z"] < 2 * a])
        rect(c, x - 12, 23, 11, 200 * float(o), GREEN)
        rect(c, x + 1, 23, 11, 200 * float(p), RUST)
        text(c, x, 6, a, 8, INK, True, align="center")
    text(c, 2, 6, "Size", 8, INK, True)
    c.showPage()


def match(c):
    c.setPageSize((WIDTH, 169))
    data = ss.load("matching")
    for xx, side in ((0, 0), (244, 1)):
        text(c, xx + 3, 154, ("First quarter", "Last quarter")[side], 10, INK, True)
        for y0 in range(40, 101, 20):
            y = 29 + (y0 - 40) * 1.8
            line(c, xx + 29, y, xx + 226, y)
            text(c, xx + 24, y - 3, y0, 8, MUTED, align="right")
        for i, m in enumerate(ss.SHELLS):
            x = xx + 50 + i * 39
            rows = [v for v in data if v["m"] == m and v["end"] == side]
            denom = sum(v["total"] - v["diagonal"] for v in rows)
            for k, col, dx in (("matched_off", RUST, -8), ("nearby", GREEN, 8)):
                y = 29 + (100 * sum(v[k] for v in rows) / denom - 40) * 1.8
                line(c, x + dx, 29, x + dx, y, col, 1.4)
                c.setFillColor(col)
                c.circle(x + dx, y, 3, stroke=0, fill=1)
            text(c, x, 13, m, 8, INK, True, align="center")
        text(c, xx + 14, 13, "m", 8, INK, True)
    c.showPage()


if __name__ == "__main__":
    c = Canvas(str(ss.ROOT / "build/sparse-figures.pdf"), invariant=1)
    for f in (crosses, sizes, match):
        f(c)
    c.save()
