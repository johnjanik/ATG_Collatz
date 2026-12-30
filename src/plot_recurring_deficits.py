"""Figures for the gap study. The exploratory window is a single integer."""

from math import log2

from deficit_sample import ROOT, load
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


def mass(c):
    c.setPageSize((WIDTH, 155))
    text(
        c,
        0,
        142,
        "Percent of all off-diagonal weight in the tested class",
        10,
        INK,
        True,
    )
    for i in range(4):
        y = 24 + 32 * i
        line(c, 38, y, 465, y, HAIR)
        text(c, 32, y - 3, f"{10 * i}%", 8, MUTED, align="right")
    for v in load("tests"):
        if v["m"] < 52:
            continue
        x = 106 + 144 * ((v["m"] - 52) // 4) + (v["fold"] * 2 - 1) * 17
        rect(c, x - 14, 24, 28, 320 * v["F_w"] / v["off"], MUTED)
        rect(c, x - 14, 24, 28, 320 * v["H_w"] / v["off"], GREEN)
        text(c, x, 12, str(v["fold"]), 8, MUTED, align="center")
        if not v["fold"]:
            text(c, x + 17, 1, f"m = {v['m']}", 8, INK, True, "center")
    rect(c, 57, 121, 9, 9, GREEN)
    text(c, 71, 122, "Below the mean-ratio cutoff", 8, GREEN, True)
    rect(c, 231, 121, 9, 9, MUTED)
    text(c, 245, 122, "Other eligible weight", 8, MUTED, True)
    c.showPage()


def shifts(c):
    c.setPageSize((WIDTH, 165))
    text(c, 0, 150, "Shared deficient gaps per shift at m = 60", 10, INK, True)
    vals = [r for r in load("shifts") if r["m"] == 60]
    for i in (0, 300, 600, 900):
        y = 27 + 0.118 * i
        line(c, 36, y, 467, y, HAIR)
        text(c, 29, y - 3, i, 8, MUTED, align="right")

    def X(k):
        return 247 + k * 0.0127

    for a in range(-15000, 15001, 5000):
        text(c, X(a), 13, f"{a:,}", 8, MUTED, align="center")
    line(c, X(0), 27, X(0), 136, MUTED)
    for r in vals:
        y = 27 + 0.118 * r["gaps"]
        x = X(r["k"])
        col = RUST if r["k"] == 9720 else GREEN
        line(c, x, 27, x, y, col, 1.2)
        c.setFillColor(col)
        c.circle(x, y, 2.1, stroke=0, fill=1)
    text(c, X(9720) - 6, 133, "+9,720", 8, RUST, True, "right")
    text(c, 248, 0, "Signed shift", 8, INK, True, "center")
    c.showPage()


def window(c):
    c.setPageSize((WIDTH, 175))
    text(
        c,
        0,
        162,
        "Available lift pairs for one recorded history at m = 60",
        10,
        INK,
        True,
    )
    for i in (0, 7, 14, 21, 28):
        y = 29 + 4.3 * i
        line(c, 43, y, 465, y, HAIR)
        text(c, 35, y - 3, f"2^{i}" if i else "1", 8, MUTED, align="right")
    for i, v in enumerate(load("windows")):
        x = 59 + i * 32.5
        if v["pairs"]:
            y = 29 + 4.3 * log2(v["pairs"])
            rect(c, x - 9, 29, 18, y - 29, GREEN)
            c.setFillColor(GREEN)
            c.circle(x, y, 1.9, stroke=0, fill=1)
        else:
            text(c, x, 34, "zero", 8, RUST, True, "center")
        text(c, x, 15, i, 8, MUTED, align="center")
    text(
        c,
        248,
        1,
        "Number of preceding parity and phase records",
        8,
        INK,
        True,
        "center",
    )
    c.showPage()


def flow(c):
    c.setPageSize((WIDTH, 159))
    text(
        c, 0, 145, "Positive correction at p = 0.55, per million S votes", 10, INK, True
    )
    for i in range(4):
        y = 24 + 34 * i
        line(c, 39, y, 471, y, HAIR)
        text(c, 32, y - 3, f"{i * 0.2:.1f}", 8, MUTED, align="right")
    for v in load("balance"):
        if v["good"] or v["p"] != 11:
            continue
        a = v["pos"] * 1e6 / v["total"] / v["unit"]
        x = 78 + (v["m"] - 44) * 22 + (v["fold"] * 2 - 1) * 16
        col = GREEN if not v["fold"] else MUTED
        rect(c, x - 12, 24, 24, 170 * a, col)
        text(c, x, 28 + 170 * a, f"{a:.3f}", 7, col, True, "center")
        if not v["fold"]:
            text(c, x + 16, 9, str(v["m"]), 9, INK, True, "center")
    c.showPage()


if __name__ == "__main__":
    c = Canvas(str(ROOT / "build/deficit-plots.pdf"), invariant=1)
    for f in (mass, shifts, window, flow):
        f(c)
    c.save()
