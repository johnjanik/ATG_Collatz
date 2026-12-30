"""Vector figures for the translation and support comparisons."""

import itertools

import translated_gaps as tg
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


def key(c, x, y, col, s):
    rect(c, x, y, 9, 9, col)
    text(c, x + 14, y + 1, s, 9, col, True)


def matching(c):
    c.setPageSize((WIDTH, 170))
    key(c, 41, 153, RUST, "First shift")
    key(c, 154, 153, MUTED, "Closer phase")
    key(c, 293, 153, GREEN, "All admissible shifts")
    for y in range(0, 101, 25):
        v = 23 + y * 1.12
        line(c, 38, v, 472, v, HAIR if y else MUTED)
        text(c, 32, v - 3, f"{y}%", 8, MUTED, align="right")
    for j, d in enumerate(tg.load("summary")):
        x = 81 + 86 * j
        for a, (k, col) in enumerate(
            zip(
                ["first_overlap", "best_overlap", "allowed"],
                [RUST, MUTED, GREEN],
                strict=True,
            )
        ):
            rect(c, x - 24 + 17 * a, 23, 15, 112 * d[k] / d["off"], col)
        text(c, x, 8, d["m"], 9, INK, True, "center")
    text(c, 30, 8, "m", 9, MUTED)
    c.showPage()


def support(c):
    c.setPageSize((WIDTH, 172))
    lines = [(32, MUTED), (36, RUST), (38, GREEN)]
    for j, (m, col) in enumerate(lines):
        key(c, 44 + j * 151, 156, col, f"m = {m}")
    for i in range(0, 101, 25):
        y = 25 + 1.12 * i
        line(c, 36, y, 462, y, HAIR if i else MUTED)
        text(c, 30, y - 3, f"{i}%", 8, MUTED, align="right")

    def X(a):
        return 40 + (a - 200) * 1.25

    for i in (200, 250, 300, 350, 400, 450, 500, 534):
        text(c, X(i), 9, f"{i / 1000:.3f}", 8, MUTED, align="center")
    off = {r["m"]: r["off"] for r in tg.load("summary")}
    for m, col in lines:
        points = [
            (X(v["per_mille"]), 25 + 112 * v["weight"] / off[m])
            for v in tg.load("support")
            if v["m"] == m and v["per_mille"] >= 200
        ]
        for u, v in itertools.pairwise(points):
            line(c, *u, *v, col, 1.3)
        c.setFillColor(col)
        for x, y in points:
            c.circle(x, y, 2.2, stroke=0, fill=1)
    c.showPage()


def allowance(c):
    c.setPageSize((WIDTH, 151))
    text(
        c,
        0,
        137,
        "Positive excess above 0.56%, divided by distinct-lift weight",
        10,
        INK,
        True,
    )
    for i in range(4):
        y = 23 + 29 * i
        line(c, 51, y, 474, y, HAIR if i else MUTED)
        text(c, 45, y - 3, f"{i / 2:.1f}%", 8, MUTED, align="right")
    for r in tg.load("allowance"):
        if r["m"] != 38 or r["block"] == 8:
            continue
        x = 78 + 52 * r["block"]
        v = 100 * r["excess1250"] / 1250 / r["off"]
        rect(c, x - 15, 23, 30, v * 58, GREEN if v < 0.56 else RUST)
        text(c, x, 28 + v * 58, f"{v:.3f}", 8, INK, align="center")
        text(c, x, 8, r["block"], 9, INK, True, "center")
    text(c, 10, 8, "Block", 8, MUTED)
    c.showPage()


if __name__ == "__main__":
    c = Canvas(str(tg.ROOT / "build/gap-plots.pdf"), invariant=1)
    matching(c)
    support(c)
    allowance(c)
    c.save()
