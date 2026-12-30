"""Vector figures for the joint-selection calculation."""

from itertools import pairwise
from math import comb, log2

from plot_continuation_summary import (
    GREEN,
    HAIR,
    INK,
    MUTED,
    ROOT,
    RUST,
    WIDTH,
    Canvas,
    line,
    rect,
    table,
    text,
)


def recurrence(c):
    c.setPageSize((WIDTH, 165))
    text(c, 0, 151, "Mean number of distinct-end pairs per union", 9.5, INK, True)
    text(c, WIDTH, 151, "Complete shell, m = 34", 8.8, MUTED, align="right")

    def x(r):
        return 36 + 42 * r

    def y(v):
        return 31 + (log2(v) / log2(10)) * 11.8

    for e in [0, 2, 4, 6, 8]:
        t = y(10**e)
        line(c, 32, t, WIDTH - 14, t, HAIR)
        text(
            c,
            27,
            t - 3,
            ["1", "100", "10k", "1m", "100m"][e // 2],
            8.4,
            MUTED,
            align="right",
        )
    for r in range(11):
        text(c, x(r), 17, r, 8.2, MUTED, align="center")
    text(c, 246, 2, "Positions in the union", 8.5, MUTED, align="center")
    for e, color in [(1, GREEN), (2, RUST)]:
        pts = []
        for row in table("joint_selections_unions"):
            if (
                row["m"] == "34"
                and int(row["e"]) == e
                and (r := int(row["size"])) <= 10
            ):
                pts.append((x(r), y(int(row["hits"]) / int(row["choices"]))))
        for a, b in pairwise(pts):
            line(c, *a, *b, color, 1.6)
        c.setFillColor(color)
        for a, b in pts:
            c.circle(a, b, 2.3, stroke=0, fill=1)
        a, b = pts[4]
        text(c, a + 12, b + (6 if e == 1 else -17), f"Modulo {6**e}", 8.6, color, True)
    c.showPage()


def anchors(c):
    c.setPageSize((WIDTH, 188))
    text(
        c,
        0,
        173,
        "Mean after extending a fixed pair of positions to ten",
        9.5,
        INK,
        True,
    )
    text(c, WIDTH, 173, "561 choices, modulo 6", 8.8, MUTED, align="right")
    rows = []
    for r in table("joint_selections_bases"):
        if r["m"] == "34" and r["e"] == "1":
            rows.append((int(r["ext5"]) / comb(32, 8), int(r["i"]), int(r["j"])))
    rows.sort()

    def x(i):
        return 38 + 418 * i / 560

    def y(v):
        return 32 + (v - 700) * 0.093

    for v in (750, 1000, 1250, 1500, 1750, 2000):
        line(c, 33, y(v), WIDTH - 15, y(v), HAIR)
        text(c, 30, y(v) - 3, f"{v:,}", 8.1, MUTED, align="right")
    for i, (v, a, b) in enumerate(rows):
        color = RUST if {a, b} & {0, 16, 17, 33} else GREEN
        rect(c, x(i) - 0.56, y(v) - 1.3, 1.15, 2.6, color)
    for i in [0, 139, 279, 419, 560]:
        text(c, x(i), 17, i + 1, 8.2, MUTED, align="center")
    text(c, 246, 2, "Rank of the starting selection", 8.5, MUTED, align="center")
    text(c, 48, 135, "Touches 0, 16, 17 or 33", 9, RUST, True)
    text(c, 48, 112, "All other choices", 9, GREEN, True)
    text(c, 447, 140, "{0, 17}", 8.8, RUST, True, "right")
    c.showPage()


if __name__ == "__main__":
    c = Canvas(str(ROOT / "build/joint-selections-plots.pdf"), invariant=1)
    c.setTitle("Overlapping selections at m = 34")
    recurrence(c)
    anchors(c)
    c.save()
