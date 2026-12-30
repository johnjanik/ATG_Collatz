"""The middle-interval census and the Walsh follow-up as vector figures."""

import itertools
from math import log10

from reportlab.lib.colors import HexColor

from plot_continuation_summary import (
    GREEN,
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

PALE = HexColor("#DFEFED")
BLUE = HexColor("#376CA3")
WARM = HexColor("#FBEAD9")


def dot(c, x, y, color, r=2.7):
    c.setFillColor(color)
    c.circle(x, y, r, stroke=0, fill=1)


def legend(c, x, y, col, label):
    dot(c, x + 3, y + 3, col)
    text(c, x + 10, y, label, 8.6, col, True)


def chart(c, rows):
    c.setPageSize((WIDTH, 195))
    text(c, 1, 182, "Weighted count by matching block", 11, INK, True)
    for k, m in enumerate((29, 30, 32)):
        legend(c, 300 + 60 * k, 182, (GREEN, RUST, BLUE)[k], f"m = {m}")
    for n in range(5):
        y = 24 + 34 * n
        text(c, 22, y - 3, f"{n * 0.2:.1f}", 8, MUTED, align="right")
        line(c, 30, y, WIDTH - 1, y)
    for j in range(8):
        group = [x for x in rows if int(x["block"]) == j]
        x = 54 + j * 56
        text(c, x, 7, j, 9, INK, True, "center")
        for i, r in enumerate(group):
            rect(
                c,
                x - 16 + i * 11,
                24,
                9,
                170 * float(r["K_mid"]),
                (GREEN, RUST, BLUE)[i],
            )


def comparisons(c, rows):
    c.setPageSize((WIDTH, 168))
    text(c, 0, 154, "Last block, absolute relative error", 10.5, INK, True)
    legend(c, 273, 154, RUST, "Uniform")
    legend(c, 355, 154, GREEN, "Weight eligible")

    def X(v):
        return 67 + 96 * (log10(v) + 5)

    for i in range(5):
        x = X(10 ** (i - 5))
        line(c, x, 22, x, 135)
        text(
            c,
            x,
            7,
            ["0.001%", "0.01%", "0.1%", "1%", "10%"][i],
            8.4,
            MUTED,
            align="center",
        )
    for i, r in enumerate(r for r in rows if int(r["block"]) == 7):
        y = 119 - 38 * i
        x, u = [X(abs(float(r[k]) - 1)) for k in ("RV", "R0")]
        text(c, 1, y - 3, "m = " + r["m"], 9, INK, True)
        line(c, x, y, u, y, INK, 1.0)
        dot(c, x, y, GREEN, 3.8)
        dot(c, u, y, RUST, 3.8)


def mass(c):
    c.setPageSize((WIDTH, 258))
    rows = [
        r
        for r in table("intermediate_reference")
        if r["m"] == "32" and r["block"] == "7"
    ]
    text(c, 0, 245, "Last block at m = 32", 10.8, INK, True)
    legend(c, 211, 245, INK, "Observed")
    legend(c, 294, 245, RUST, "Uniform")
    legend(c, 365, 245, GREEN, "Weight eligible")

    def X(a):
        return 40 + 15.2 * a

    middle = [int(r["A"]) for r in rows if int(r["middle"])]
    lo, hi = min(middle), max(middle) + 1
    rect(c, X(lo) - 7.6, 108, X(hi) - X(lo), 119, PALE)
    text(c, X(21), 186, "Middle interval", 8.4, GREEN, True, "center")
    for k in range(4):
        y = 108 + 33 * k
        line(c, 31, y, WIDTH - 1, y)
        text(c, 26, y - 3, f"{5 * k}%", 8, MUTED, align="right")
    for r in rows:
        rect(c, X(int(r["A"])) - 4, 108, 8, float(r["observed_prob"]) * 660, INK)
    for key, col in [("fair_prob", RUST), ("viable_prob", GREEN)]:
        points = [(X(int(r["A"])), 108 + 660 * float(r[key])) for r in rows]
        for p, q in itertools.pairwise(points):
            line(c, *p, *q, col, 1.2)
        for p in points:
            dot(c, *p, col, 1.7)
    text(
        c,
        0,
        84,
        "Observed minus weight-eligible probability, in millionths",
        9,
        INK,
        True,
    )
    for k in (-20, 0, 20):
        y = 46 + k * 1.1
        text(c, 26, y - 3, ("+" if k > 0 else "") + str(k), 8, MUTED, align="right")
        line(c, 31, y, WIDTH - 1, y, MUTED if k == 0 else HexColor("#CBDADD"))
    for r in rows:
        a = int(r["A"])
        v = 1.1e6 * (float(r["observed_prob"]) - float(r["viable_prob"]))
        rect(c, X(a) - 4, 46 + min(v, 0), 8, abs(v), GREEN if v >= 0 else RUST)
        if a % 2 == 0:
            text(c, X(a), 3, a, 8, MUTED, align="center")


def walsh(c):
    c.setPageSize((WIDTH, 196))
    rows = table("intermediate_energy")
    text(c, 0, 181, "Squared departure from the fair eligible law", 10.6, INK, True)
    legend(c, 307, 181, GREEN, "Observed")
    legend(c, 393, 181, RUST, "Reference")

    def Y(z):
        return 22 + 45 * (log10(z) + 5.5)

    for i in range(-5, -1):
        y = Y(10**i)
        line(c, 35, y, WIDTH, y)
        text(c, 28, y - 3, "1e" + str(i), 8, MUTED, align="right")
    for k, m in enumerate((29, 30, 32, 36, 38, 40)):
        x = 70 + 73 * k
        text(c, x, 7, "m = " + str(m), 8, INK, True, "center")
        data = [r for r in rows if int(r["m"]) == m]
        for j, row in enumerate(data):
            px = x + (j - 3.5) * 7.2
            y = Y(float(row["independent"]))
            line(c, px - 2.9, y, px + 2.9, y, RUST, 1.5)
            dot(c, px, Y(float(row["discrepancy"])), GREEN, 1.7)


if __name__ == "__main__":
    c = Canvas(str(ROOT / "build" / "intermediate-plots.pdf"), invariant=True)
    c.setTitle("Intermediate agreement and weighted counts")
    rows = table("intermediate_blocks")
    for plot in [chart, comparisons]:
        plot(c, rows)
        c.showPage()
    mass(c)
    c.showPage()
    walsh(c)
    c.showPage()
    c.save()
