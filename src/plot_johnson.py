"""Vector figures for the Johnson product paper."""

import csv
import itertools
from math import comb
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

OUT = Path("build/johnson")
OUT.mkdir(exist_ok=True)
for key, face in [("B", "VeraBd"), ("R", "Vera")]:
    pdfmetrics.registerFont(
        TTFont(key, str(Path(reportlab.__file__).parent / "fonts" / (face + ".ttf")))
    )
navy, teal, ink, muted, border, pale, sky, white, rust = [
    HexColor(s)
    for s in (
        "#0E2B42",
        "#006E63",
        "#0D3045",
        "#476173",
        "#BCD0D8",
        "#E6F4F1",
        "#EFF4F8",
        "#FFFFFF",
        "#994621",
    )
]


def txt(c, x, y, s, size, color=ink, font="R", align=0):
    c.setFillColor(color)
    c.setFont(font, size)
    [c.drawString, c.drawCentredString, c.drawRightString][align](x, y, s)


def panel(c, x, y, w, h, color):
    c.setFillColor(color)
    c.rect(x, y, w, h, stroke=0, fill=1)


def line(c, x, y, x2, y2, color=border, width=0.6):
    c.setStrokeColor(color)
    c.setLineWidth(width)
    c.line(x, y, x2, y2)


def data(name):
    with Path(f"data/johnson_{name}.csv").open() as f:
        return list(csv.DictReader(f))


def series(c, points, col):
    for prev, pt in itertools.pairwise(points):
        line(c, *prev, *pt, col, 1.3)
    c.setFillColor(col)
    for x, y in points:
        c.circle(x, y, 2.3, stroke=0, fill=1)


c = Canvas(str(OUT / "figures.pdf"), pagesize=(488, 116), invariant=True)
c.setTitle("Delsarte bounds for Collatz pairs")
txt(c, 0, 104, "Binary distance as a share of the tested half", 10, navy, "B")
txt(c, 488, 104, "Limiting upper cutoffs", 8, muted, "R", 2)
end = 0.4339779427857773
for side, y, start in [("First half", 73, 0.125), ("Second half", 37, 0.042)]:
    txt(c, 0, y, side, 9, navy, "B")
    x0, x1, x2 = [90 + 794 * d for d in (start, end, 0.464)]
    panel(c, 90, y - 3, 397, 14, sky)
    panel(c, x0, y - 3, x1 - x0, 14, teal)
    panel(c, x1, y - 3, x2 - x1, 14, rust)
    txt(c, x0, y - 15, f"{start:.1%}", 8, navy, "B", 1)
    txt(c, x1 - 1, y - 15, "43.40%", 8, teal, "B", 2)
    txt(c, x2 - 3, y - 15, "46.4%", 8, rust, "B", 0)
    for xx in (x0, x1, x2):
        line(c, xx, y - 5, xx, y + 12, navy)
txt(
    c,
    0,
    2,
    "The rust segment can now be removed. Uneven window weights lower the upper cutoff further.",
    8,
    muted,
)
c.showPage()

c.setPageSize((488, 159))
txt(c, 0, 146, "Where the uniform weighted pairs concentrate", 10, navy, "B")
txt(c, 488, 146, "Two windows of 256 bits", 8, muted, "R", 2)
n = 256
w = 144
base = [comb(w, j) * comb(n - w, j) for j in range(n - w + 1)]
vals = [0] * (2 * len(base) - 1)
for j, v in enumerate(base):
    for k, vv in enumerate(base):
        vals[j + k] += v * vv
bias = [v * 28 ** (2 * n - 2 * i) * 22 ** (2 * i) for i, v in enumerate(vals)]


def xx(d):
    return 15 + 454 * (d - 0.34) / 0.24


panel(c, xx(0.464), 22, xx(0.58) - xx(0.464), 105, sky)
for x in [0.34, 0.38, 0.42, 0.46, 0.50, 0.54, 0.58]:
    txt(c, xx(x), 7, f"{x:.0%}", 8, muted, "R", 1)
line(c, 15, 22, 469, 22)
for vec, col in [(vals, muted), (bias, teal)]:
    pts = [
        (xx(j / n), 22 + 96 * float(v / sum(vec)) / 0.075)
        for j, v in enumerate(vec)
        if 0.34 <= j / n <= 0.58
    ]
    for p, q in itertools.pairwise(pts):
        line(c, *p, *q, col, 1.5)
line(c, xx(0.464), 22, xx(0.464), 127, rust, 1)
txt(c, 20, 107, "With kernel", 8, teal, "B")
txt(c, 457, 107, "Without kernel", 8, muted, "B", 2)
txt(c, xx(0.464), 130, "Old cutoff", 8, rust, "B", 1)
c.showPage()

c.setPageSize((488, 163))
txt(c, 0, 149, "Maximum on the first half divided by the target", 10, navy, "B")
txt(c, 488, 149, "Two equal windows", 8, muted, "R", 2)
for v in [0, 1, 2, 4, 6]:
    yy = 24 + 14 * v
    line(c, 32, yy, 469, yy, rust if v == 1 else border)
    txt(c, 23, yy - 3, str(v), 8, rust if v == 1 else muted, "R", 2)
for j in range(7):
    txt(c, 40 + 70 * j, 9, str(12 + 2 * j), 8, muted, "R", 1)
for rate, col in [("600", teal), ("792", navy)]:
    pts = [
        (40 + 70 * i, 24 + 14 * float(r["max_ratio"]))
        for i, r in enumerate(
            [r for r in data("lp") if r["permille"] == rate and r["side"] == "U"]
        )
    ]
    series(c, pts, col)
txt(c, 43, 118, "Population exponent 0.600", 8, teal, "B")
txt(c, 43, 100, "Population exponent 0.792", 8, navy, "B")
txt(c, 250, 0, "Window length", 7, muted, "B", 1)
c.showPage()

c.setPageSize((488, 162))
txt(c, 0, 149, "Matching three residues modulo six", 10, navy, "B")
txt(c, 488, 149, "Error relative to each prediction", 8, muted, "R", 2)
for j, side in enumerate("UV"):
    left = 42 + j * 245
    txt(c, left, 127, "First half" if j == 0 else "Second half", 9, navy, "B")
    for r in [-0.1, 0, 0.2, 0.4]:
        yy = 46 + r * 165
        line(c, left, yy, left + 183, yy, border if r else muted)
        txt(c, left - 7, yy - 3, f"{r:.0%}", 7.5, muted, "R", 2)
    block = [r for r in data("means") if r["side"] == side and r["group"] == "Q"]
    for i, r in enumerate(block):
        txt(c, left + 6 + i * 34, 16, r["m"], 8, muted, "R", 1)
    for key, col in [("error_J", rust), ("error_local", teal)]:
        series(
            c,
            [
                (left + 6 + i * 34, 46 + 165 * float(r[key]))
                for i, r in enumerate(block)
            ],
            col,
        )
txt(c, 42, 1, "Weight-only prediction", 8, rust, "B")
txt(c, 284, 1, "With affine residue conditions", 8, teal, "B")
c.showPage()
c.save()
