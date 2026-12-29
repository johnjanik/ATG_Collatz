"""Vector illustrations for the agreement exponents and exact pair counts."""

import csv
from itertools import pairwise
from math import comb, log2
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parents[1]
for face in ("Vera", "VeraBd"):
    name = Path(reportlab.__file__).parent / "fonts" / (face + ".ttf")
    pdfmetrics.registerFont(TTFont(face, str(name)))
ink, slate, teal, shade, rule, orange, white = map(
    HexColor,
    ("#173249", "#445D75", "#006C65", "#DBEFEA", "#CBDAE5", "#B7481C", "#FFFFFF"),
)
c = Canvas(
    str(ROOT / "build/continuation-figures.pdf"), pagesize=(476, 177), invariant=True
)
c.setTitle("The agreement test and the exact counts at m = 28")


def label(x, y, text, size=9, color=ink, bold=False, align="center"):
    c.setFillColor(color)
    c.setFont("VeraBd" if bold else "Vera", size)
    {"center": c.drawCentredString, "left": c.drawString, "right": c.drawRightString}[
        align
    ](x, y, str(text))


def line(x, y, u, v, color=rule, width=0.6):
    c.setLineWidth(width)
    c.setStrokeColor(color)
    c.line(x, y, u, v)


def series(pts, color, width=1.7):
    for (x, y), (u, v) in pairwise(pts):
        line(x, y, u, v, color, width)


def marker(x, y, color, size=3.2):
    c.setFillColor(color)
    c.setStrokeColor(white)
    c.setLineWidth(0.75)
    c.circle(x, y, size, fill=1, stroke=1)


def legend(x, y, color, caption):
    line(x, y, x + 14, y, color, 2)
    label(x + 18, y - 3, caption, 8.6, color, True, "left")


def entropy(x):
    return -x * log2(x) - (1 - x) * log2(1 - x)


def exponents():
    t, z = 1 / 40, 3 / 1000
    theta = 2 / log2(3) - 0.7
    g = 2 * (
        2 * theta * log2(1 + z) + 2 * (1 - theta) * log2(1 - z) - log2(1 + z * z / t)
    )

    def rate(w):
        return 2 * (w * log2(1 + t) + (1 - w) * log2(1 - t))

    def x(w):
        return 36 + 427 * (w - 0.506) / 0.038

    def y(v):
        return 33 + 114 * (v + 0.0002) / 0.0014

    label(0, 165, "Exponent × 1,000", 10, ink, True, "left")
    legend(161, 168, orange, "Threshold g")
    legend(277, 168, teal, "Upper bound on each bin")
    c.setFillColor(shade)
    c.rect(x(0.506), 33, x(0.513) - x(0.506), 114, fill=1, stroke=0)
    for v in (-0.2, 0, 0.3, 0.6, 0.9, 1.2):
        line(x(0.506), y(v / 1000), x(0.544), y(v / 1000))
        label(29, y(v / 1000) - 3, f"{v:.1f}", 8.5, slate, align="right")
    for w in (0.506, 0.513, 0.520, 0.525, 0.530, 0.537, 0.544):
        line(x(w), 30, x(w), 33, slate)
        label(x(w), 18, f"{w:.3f}", 8.5, slate)
    label(247, 3, "Fraction of agreements", 9, ink, True)
    line(x(0.506), y(g), x(0.544), y(g), orange, 1.6)
    line(x(0.506), y(rate(0.506)), x(0.513), y(rate(0.513)), teal, 1.8)
    marker(x(0.513), y(rate(0.513)), teal)
    series(
        [
            (x(w), y(rate(w) - 1 + entropy(w)))
            for w in (0.513 + 0.031 * i / 160 for i in range(161))
        ],
        teal,
        1.8,
    )
    c.setFillColor(white)
    c.setStrokeColor(teal)
    c.setLineWidth(1.2)
    c.circle(x(0.513), y(rate(0.513) - 1 + entropy(0.513)), 2.5, fill=1, stroke=1)
    peak = (1 + t) ** 2 / (2 + 2 * t * t)
    marker(x(peak), y(log2(1 + t * t)), teal)
    c.showPage()


def histogram():
    with (ROOT / "data/continuation_totals.csv").open() as f:
        n = next(int(row["eligible"]) for row in csv.DictReader(f) if row["m"] == "28")
    with (ROOT / "data/continuation_pairs.csv").open() as f:
        counts = {
            int(row["agreements"]): int(row["distinct_terminal"])
            for row in csv.DictReader(f)
            if row["m"] == "28"
        }

    def x(a):
        return 36 + 427 * (a - 29) / 22

    def y(v):
        return 33 + 114 * (v + 36) / 36

    label(0, 165, "Log base 2 of mass", 10, ink, True, "left")
    legend(128, 168, orange, "Sufficient bound")
    legend(257, 168, slate, "Fair words")
    legend(354, 168, teal, "Exact counts")
    for v in range(-36, 1, 9):
        line(36, y(v), 463, y(v))
        label(29, y(v) - 3, v, 8.5, slate, align="right")
    for a in range(29, 52, 2):
        line(x(a), 30, x(a), 33, slate)
        label(x(a), 18, a, 8.5, slate)
    label(247, 3, "Agreeing positions out of 56", 9, ink, True)
    bins = range(29, 52)
    series([(x(a), y(-28 * (1 - entropy(a / 56)))) for a in bins], orange)
    series([(x(a), y(log2(comb(56, a)) - 56)) for a in bins], slate, 1.5)
    for a in bins:
        marker(x(a), y(log2(counts[a] / (n * n))), teal, 2.8)
    c.showPage()


exponents()
histogram()
c.save()
