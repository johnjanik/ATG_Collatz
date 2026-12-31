"""Vector figures for the sparse occupancy proof and shell comparison."""

import csv
from math import log2
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

for tag, name in [("R", "Vera"), ("B", "VeraBd")]:
    pdfmetrics.registerFont(
        TTFont(tag, str(Path(reportlab.__file__).parent / "fonts" / (name + ".ttf")))
    )
ink, teal, red, guide, grey, light = [
    HexColor(x)
    for x in ("#0E2B42", "#006E63", "#B14519", "#CCD9E0", "#476173", "#DEF2EE")
]
c = Canvas("build/sparse-occupancy/figures.pdf", pagesize=(488, 200), invariant=True)


def label(x, y, text, size=9, col=grey, bold=False, align="left"):
    c.setFillColor(col)
    c.setFont("B" if bold else "R", size)
    {"mid": c.drawCentredString, "left": c.drawString, "right": c.drawRightString}[
        align
    ](x, y, text)


def line(x, y, X, Y, color=guide, width=0.55):
    c.setStrokeColor(color)
    c.setLineWidth(width)
    c.line(x, y, X, Y)


def dot(x, y, color, r=3):
    c.setFillColor(color)
    c.circle(x, y, r, stroke=0, fill=1)


def rect(x, y, w, h, col):
    c.setFillColor(col)
    c.rect(x, y, w, h, fill=1, stroke=0)


x = 185
z = [0]
for i in range(25):
    z.append(z[-1] - 1 + (x % 2) * log2(3))
    x = (3 * x + 1) // 2 if x % 2 else x // 2


def px(i):
    return 32 + 17.6 * i


def py(v):
    return 141 + 18 * v


label(0, 186, "How a prescribed word acquires an earlier entrance", 11, ink, True)
for i, j in [(2, 7), (8, 15)]:
    rect(px(i), 31, px(j) - px(i), 140, light)
for i in [0, -2, -4, -6]:
    line(px(0), py(i), px(25), py(i))
    label(23, py(i) - 3, str(i), 8, align="right")
for i in [0, 2, 7, 8, 15, 20, 25]:
    label(px(i), 20, str(i), 8, align="mid")
for i in range(25):
    line(px(i), py(z[i]), px(i + 1), py(z[i + 1]), ink, 1.5)
for a, b in [(4, 6), (10, 13)]:
    for i in range(a, b):
        line(px(i), py(z[i]), px(i + 1), py(z[i + 1]), red, 3.6)
for i, u in enumerate(z):
    if not i or u < min(z[:i]):
        dot(px(i), py(u), teal, 3)
dot(7, 6, teal)
label(15, 3, "Running minimum", 8.5)
line(155, 6, 170, 6, red, 3.2)
label(177, 3, "Prescribed bits", 8.5)
rect(303, 1, 17, 10, light)
label(326, 3, "Intervals counted together", 8.5)
c.showPage()
data = Path("data/sparse-occupancy")
with (data / "pairs.csv").open() as f:
    pairs = [r for r in csv.DictReader(f) if r["part"] == "high" and r["m"] == "36"]
label(0, 185, "Four-bit agreements among high pairs at m = 36", 11, ink, True)
for i, (title, row) in enumerate(
    zip(
        ("All compatible pairs", "Ordinary gap cutoff", "Reduced gap cutoff"),
        pairs,
        strict=True,
    )
):
    y = 136 - 50 * i
    label(0, y + 4, title, 8.7, ink, True)
    label(0, y - 10, f"{int(row['pairs']):,} pairs", 8.5)
    for j, (val, col) in enumerate(
        zip(
            (
                float(row["expected_fair"]),
                float(row["expected_weight"]),
                int(row["hits"]),
            ),
            (grey, red, teal),
            strict=True,
        )
    ):
        Y = y + 12 - 12 * j
        rect(133, Y - 2.5, 0.424 * val, 5, col)
        label(
            138 + 0.424 * val,
            Y - 3,
            f"{val:.3f}".rstrip("0") if j < 2 else str(val),
            8.5,
            col,
            j == 2,
        )
for X, txt, col in (
    (0, "Fair bits", grey),
    (135, "Fixed segment weights", red),
    (362, "Observed", teal),
):
    rect(X, 3, 14, 5, col)
    label(X + 19, 2, txt, 8.5, ink)
c.showPage()
c.save()
