"""Depth averages and the exact uncovered intervals."""

import csv
import itertools
from fractions import Fraction as F
from math import log10
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parents[1]

fonts = Path(reportlab.__file__).resolve().parent / "fonts"
for face in ("Vera", "VeraBd"):
    pdfmetrics.registerFont(TTFont(face, str(fonts / (face + ".ttf"))))
ink, teal, orange, grid, pale, slate, shade = map(
    HexColor,
    ["#173249", "#006C65", "#BD461C", "#CDDAE3", "#EAF4F3", "#465C6C", "#FBE5D6"],
)
pdf = Canvas(
    str(ROOT / "build/average-figures.pdf"), pagesize=(476, 259), invariant=True
)
pdf.setTitle("Averages on consecutive Collatz depths")


def label(x, y, s, size=9, color=slate, align="left", bold=False):
    pdf.setFillColor(color)
    pdf.setFont("VeraBd" if bold else "Vera", size)
    out = {
        "left": pdf.drawString,
        "right": pdf.drawRightString,
        "center": pdf.drawCentredString,
    }
    out[align](x, y, str(s))


def line(x, y, u, v, color=grid, width=0.5):
    pdf.setLineWidth(width)
    pdf.setStrokeColor(color)
    pdf.line(x, y, u, v)


def rows(name):
    with (ROOT / "data" / (name + ".csv")).open() as f:
        table = csv.reader(f)
        next(table)
        return [tuple(map(int, r)) for r in table]


def square(x, y, w, h, color):
    pdf.setFillColor(color)
    pdf.rect(x, y, w, h, stroke=0, fill=1)


def dot(x, y, color, r=1.15):
    pdf.setFillColor(color)
    pdf.circle(x, y, r, stroke=0, fill=1)


def title(s):
    label(32, 240, s, 11.5, ink, bold=True)


def axes(left, right, lo, hi, xt, yt, heading, x0=37, x1=461, y0=46, y1=202):
    def px(x):
        return x0 + (x1 - x0) * (x - left) / (right - left)

    def py(y):
        return y0 + (y1 - y0) * (y - lo) / (hi - lo)

    square(x0, y0, x1 - x0, y1 - y0, HexColor("#F2F6F9"))
    for x in xt:
        line(px(x), y0, px(x), y1)
        label(px(x), y0 - 12, x, 8, align="center")
    for y, t in yt:
        line(x0, py(y), x1, py(y))
        label(x0 - 6, py(y) - 2.6, t, 8, align="right")
    label(x0, y1 + 8, heading, 8.5)
    return px, py


# Geometric intervals from the original 729 island example.
x = 83_987_887_551
s = 0
P = []
A = []
for i in range(300):
    p = F(3**i, 1 << s)
    P.append(p)
    A.append(x / p)
    x = 3 * x + 1
    while x % 2 == 0:
        x //= 2
        s += 1
shifts = [4, 6, 7, 28]


def geometry(d):
    return [(P[i] * A[d + i], min(P[i + 1 : i + d + 1]) * A[d + i]) for i in shifts]


title("Four suffixes divide one interval")
label(32, 213, "Normalized residue in billions at depth 254", 8.7)


def xcoord(v):
    return 36 + 420 * (v - 450) / 450


palette = [teal, ink, HexColor("#34938C"), HexColor("#53768D")]
for i, ((a, b), color) in enumerate(zip(geometry(254), palette)):
    l = max(450, float(a / 10**9))
    r = min(900, float(b / 10**9))
    square(xcoord(l), 173, xcoord(r) - xcoord(l), 22, color)
    label(
        (xcoord(l) + xcoord(r)) / 2,
        181,
        str(shifts[i]),
        8.1,
        HexColor("#FFFFFF"),
        "center",
        True,
    )
    if i:
        line(xcoord(l), 171, xcoord(l), 197, orange, 1.0)
for v in (450, 550, 650, 750, 850, 900):
    label(xcoord(v), 160, v, 7.8, align="center")
label(36, 143, "Numbers in the bars give the shifts along the same orbit.", 8)
line(34, 132, 458, 132)
label(33, 115, "Missing weight at each join, in units of 10 to the power −15", 8.7)
for k, (i, j) in enumerate(itertools.pairwise(shifts)):
    x0 = 35 + 146 * k
    label(x0, 95, f"Shift {i} to {j}", 8.5, ink, bold=True)

    def gap(d, k=k):
        edge = geometry(d)
        return 9 * 10**26 * (1 / edge[k][1] - 1 / edge[k + 1][0])

    G = [gap(d) for d in range(254, 260)]
    for n, g in enumerate(G):
        y0 = 26
        square(x0 + 20 * n, y0, 15, float(g) * 3.8, orange)
        label(x0 + 20 * n + 7.5, 14, 254 + n, 6.9, align="center")
    label(x0 + 126, 95, f"Mean {float(sum(G) / 6):.3f}", 7.4, slate, "right")
pdf.showPage()

table = rows("average_windows")
title("How much weight stays with the same origins?")
px, py = axes(
    150,
    321,
    -1.5,
    4.35,
    [150, 175, 200, 225, 250, 275, 300, 321],
    [(v, f"{10**v:,}") for v in range(-1, 5)],
    "Average weight times H, logarithmic scale",
)
for idx, color in ((3, ink), (5, teal)):
    last = None
    for row in table:
        m, v = row[0], row[idx]
        if v == 0:
            last = None
            continue
        dot(px(m), py(log10(v / 1e32)), color, 0.85)
        if last:
            line(*last, px(m), py(log10(v / 1e32)), color, 1.35)
        last = px(m), py(log10(v / 1e32))
pdf.setDash(2, 2)
line(px(150), py(log10(2)), px(321), py(log10(2)), orange, 0.9)
pdf.setDash()
label(43, py(log10(2)) + 4, "Threshold 2", 8, orange, bold=True)
for u, c, t in [
    (36, ink, "All qualifying origins"),
    (159, teal, "All depths required"),
]:
    line(u, 17, u + 12, 17, c, 2.1)
    label(u + 17, 14, t, 8)
label(461, 14, "First depth M", 8.5, align="right")
pdf.showPage()

title("A finite run can leave a very small gap")
px, py = axes(
    150,
    285,
    -0.55,
    18.2,
    [150, 170, 190, 210, 230, 250, 270, 285],
    [(i, str(i)) for i in range(0, 19, 3)],
    "Negative base-10 logarithm of the minimum deficit",
)
for row in table:
    if row[0] > 285:
        break
    dot(px(row[0]), py(-log10(row[-1] / 1e32)), teal if row[6] > 0 else slate, 1.7)
dot(px(188), py(-log10(316194478370362 / 1e32)), orange, 3)
line(px(188) + 4, py(17.5), px(188) + 15, py(17.5), orange, 0.8)
label(
    px(188) + 18, py(17.5) - 2.5, "Smallest deficit at M = 188", 8.2, orange, bold=True
)
label(44, py(2), "Higher points mean less weight missing.", 8.2)
label(36, 15, "All windows after 277 have deficit 1.", 8)
label(461, 15, "First depth M", 8.5, align="right")
pdf.showPage()
pdf.save()
