"""Vector figures for the signed drift paper."""

import csv
import itertools
from math import comb, log2
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

OUT = Path("build/post-mark")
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
    with Path(f"data/post_mark_{name}.csv").open() as f:
        return list(csv.DictReader(f))


c = Canvas(str(OUT / "figures.pdf"), pagesize=(488, 111), invariant=True)
c.setTitle("Signed drift after the mark threshold")
txt(c, 0, 100, "Distance between two m-bit words", 10, navy, "B")
txt(c, 488, 100, "Share of positions where the bits differ", 8, muted, "R", 2)
for y, side, q in [(69, "First half", 0.125), (34, "Second half", 0.042)]:
    x0 = 90
    x1 = 90 + q * 760
    x2 = 90 + 0.464 * 760
    txt(c, 0, y, side, 9, navy, "B")
    panel(c, x0, y - 3, 380, 14, sky)
    panel(c, x1, y - 3, x2 - x1, 14, teal)
    txt(c, (x1 + x2) / 2, y, "Remaining interval", 8, white, "B", 1)
    for x, v in [(x1, q), (x2, 0.464)]:
        line(c, x, y - 6, x, y + 13, navy, 0.65)
        txt(c, x, y - 16, f"{v * 100:.1f}%", 8, ink, "B", 1)
txt(
    c,
    0,
    0,
    "The displayed range ends at 50%. Every distance above 46.4% is covered by the same upper bound.",
    8,
    muted,
)
c.showPage()

c.setPageSize((488, 181))
obs = data("pooled")[:9]
txt(c, 0, 169, "Level crossings in a prescribed weight slice", 10, navy, "B")
txt(c, 488, 169, "Two batches combined", 8, muted, "R", 2)


def xx(v):
    return 39 + 422 * (log2(v) - 6) / 4


def yy(p):
    return 41 + 110 * p / 0.7


for p in [0, 0.2, 0.4, 0.6]:
    line(c, 39, yy(p), 461, yy(p))
    txt(c, 30, yy(p) - 3, f"{p:.0%}", 8, muted, "R", 2)
px = py = 0.0
for i, row in enumerate(obs):
    m = int(row["m"])
    x = xx(m)
    y = yy(float(row["fair"]))
    txt(c, x, 27, str(m), 8, muted, "R", 1)
    if i:
        line(c, px, py, x, y, rust, 1.3)
    px, py = x, y
for row in obs:
    x = xx(int(row["m"]))
    y = yy(float(row["crossing_probability"]))
    c.setFillColor(teal)
    c.circle(x, y, 2.5, stroke=0, fill=1)
c.circle(228, 141, 2.6, stroke=0, fill=1)
txt(c, 236, 138, "Genuine starts", 8, teal, "B")
line(c, 341, 141, 357, 141, rust, 1.3)
txt(c, 364, 138, "Fair walk", 8, rust, "B")
txt(c, 250, 5, "Shell exponent m  (logarithmic scale)", 8, muted, "B", 1)
c.showPage()

c.setPageSize((488, 130))
panel(c, 0, 0, 488, 130, sky)
txt(c, 12, 113, "Invert from the query to the minimum", 10, ink, "B")
coords = [
    (32, 91),
    (84, 78),
    (120, 84),
    (186, 38),
    (242, 12),
    (283, 31),
    (341, 28),
    (392, 54),
    (460, 73),
]
for u, v in itertools.pairwise(coords):
    line(c, *u, *v, teal, 1.5)
for j, cap, ox, oy in [
    (0, "Entrance", -17, 9),
    (4, "Minimum", -62, 1),
    (8, "Query", -33, 11),
]:
    x, y = coords[j]
    c.setFillColor(navy)
    c.circle(x, y, 2.8, stroke=0, fill=1)
    txt(c, x + ox, y + oy, cap, 8, ink, "B")
line(c, 242, 12, 460, 12)
line(c, 460, 12, 460, 73, rust, 1.1)
txt(c, 450, 20, "Gain", 8, rust, "B", 2)
txt(c, 478, 113, "Height profile, schematic", 8, muted, "R", 2)
c.showPage()

c.setPageSize((488, 111))
txt(c, 0, 99, "What is exact in the obstruction construction?", 10, ink, "B")
for x, w, label, col in [
    (0, 92, "First K steps", teal),
    (92, 140, "Middle of the past", rust),
    (232, 98, "Last L steps", teal),
    (330, 158, "All continuation bits", teal),
]:
    panel(c, x, 54, w - 1, 28, col)
    txt(c, x + w / 2, 65, label, 8, white, "B", 1)
txt(c, 0, 39, "n", 9, navy, "B")
txt(c, 162, 39, "Unjoined", 8, rust, "B", 1)
txt(c, 330, 39, "Y", 9, navy, "B", 1)
txt(c, 488, 39, "Z", 9, navy, "B", 2)
txt(
    c,
    0,
    12,
    "Widths are schematic. The central affine prediction misses the required integer by a nonzero amount.",
    8,
    muted,
)
c.showPage()

c.setPageSize((488, 164))
txt(c, 0, 152, "Where the weighted U pairs fall at m = 26", 10, ink, "B")
txt(c, 488, 152, "Share of total kernel weight", 8, muted, "R", 2)
rows = [r for r in data("distances") if r["m"] == "26" and r["side"] == "U"]
values = [
    int(row["ordered_pairs"]) * 28 ** (26 - d) * 22**d for d, row in enumerate(rows)
]
for j in [0, 0.05, 0.10, 0.15]:
    line(c, 36, 34 + 640 * j, 480, 34 + 640 * j)
    txt(c, 30, 31 + 640 * j, f"{j:.0%}", 8, muted, "R", 2)
py = 0.0
for d, v in enumerate(values):
    x = 42 + d * 16.5
    y = 640 * v / sum(values)
    panel(c, x - 6, 34, 12, y, teal if 0.125 < d / 26 < 0.464 else border)
    if d % 2 == 0:
        txt(c, x, 21, str(d), 8, muted, "R", 1)
    yr = 34 + 640 * comb(26, d) * (0.56 ** (26 - d)) * (0.44**d)
    if d:
        line(c, x - 16.5, py, x, yr, rust, 1)
    py = yr
txt(c, 78, 122, "Open interval", 8, teal, "B")
panel(c, 63, 122, 9, 7, teal)
line(c, 328, 125, 343, 125, rust, 1)
txt(c, 351, 122, "Weighted fair pairs", 8, rust, "B")
txt(c, 248, 2, "Number of mismatched bits", 8, muted, "B", 1)
c.showPage()
c.save()
