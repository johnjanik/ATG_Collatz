"""Terminal multiplicities, least origins and a finite record trajectory."""

import csv
from math import log2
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
    str(ROOT / "build/suffix-figures.pdf"), pagesize=(476, 259), invariant=True
)
pdf.setTitle("Multiplicity and size of Collatz suffixes")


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


def scale(xlo, xhi, ylo, yhi, xt, yt, ylab, yfmt=str):
    px = lambda x: 35 + 425 * (x - xlo) / (xhi - xlo)
    py = lambda y: 48 + 158 * (y - ylo) / (yhi - ylo)
    square(35, 48, 425, 158, HexColor("#F2F6F9"))
    for x in xt:
        line(px(x), 48, px(x), 206)
        label(px(x), 35, x, 8, align="center")
    for y in yt:
        line(35, py(y), 460, py(y))
        label(29, py(y) - 2.7, yfmt(y), 8, align="right")
    label(35, 215, ylab, 8.7)
    label(458, 19, "Odd steps, d", 8.7, align="right")
    return px, py


title("How many starts reach the same integer in a cell?")
best = {}
for k, y, e, o, n in rows("suffix_cells"):
    if k == 729:
        best[e, o] = max(best.get((e, o), 0), n)
colors = list(
    map(
        HexColor,
        [
            "#F0F4F7",
            "#C6E9E4",
            "#8ACEC4",
            "#3AA49A",
            "#067E77",
            "#2C5976",
            "#173249",
            "#BD461C",
        ],
    )
)
label(32, 217, "Odd count, O", 8.8)
label(229, 217, "Largest count at one integer", 8.3)
for n in range(1, 8):
    x = 359 + 15.9 * (n - 1)
    square(x, 215.5, 14.5, 10.8, colors[n])
    label(x + 7.25, 217.1, n, 8, ink if n < 4 else HexColor("#FFFFFF"), "center", True)
for i in range(38):
    for j in range(24):
        square(
            32 + 11.4 * i,
            48 + 6.5 * j,
            10.7,
            5.9,
            colors[best.get((729 + i, 438 + j), 0)],
        )
    if i % 5 == 0 or i == 37:
        label(37.5 + 11.4 * i, 35, i, 8, align="center")
for j in [0, 4, 8, 12, 16, 20, 23]:
    label(28, 48.5 + 6.5 * j, 438 + j, 8, align="right")
label(249, 16, "Divisions since the first wrap, E − 729", 8.7, align="center")
pdf.showPage()

title("Least odd start for each populated pair of counts")
px, py = scale(
    0,
    305,
    0,
    40,
    range(0, 301, 50),
    range(0, 41, 8),
    "Base-2 logarithm of the least start",
)
rows_scan = rows("suffix_scan")
top = log2(10**11)
pdf.setDash(2, 2)
line(35, py(top), 460, py(top), slate, 0.7)
pdf.setDash()
label(41, py(top) + 3, "Search cutoff", 8, slate)
low = {}
for d, s, n, x, y in rows_scan:
    low[d] = min(low.get(d, x), x)
    dot(px(d), py(log2(x)), HexColor("#8CC6C3"), 1.05)
for d, x in low.items():
    dot(px(d), py(log2(x)), ink if d < 288 else orange, 1.38)
for x, col, s in [
    (37, HexColor("#8CC6C3"), "Each pair (d, s)"),
    (135, ink, "Minimum at d"),
    (225, orange, "One origin for d = 288–300"),
]:
    dot(x, 21.9, col, 2.4)
    label(x + 6, 19, s, 8)
pdf.showPage()

title("One start enters and leaves the gain interval")
px, py = scale(
    220,
    337,
    -0.01,
    0.14,
    [220, 240, 260, 280, 300, 320, 337],
    [0, 0.03, 0.06, 0.09, 0.12],
    "Bits per division",
    lambda f: f"{f:.2f}",
)
alpha = log2(3)
c = 2 / (2 - alpha)
lo, hi = 1 / (40 - c), 1 / (20 - c)
square(px(220), py(lo), 425, py(hi) - py(lo), shade)
for z in (lo, hi):
    line(px(220), py(z), px(337), py(z), HexColor("#D68E68"), 0.6)
x = 83987887551
last_g = last_h = 0.0
s = 0
for d in range(1, 338):
    x = 3 * x + 1
    while x % 2 == 0:
        x //= 2
        s += 1
    g = alpha * d / s - 1
    h = log2(x) / s
    if d > 220:
        line(px(d - 1), py(last_g), px(d), py(g), teal, 1.5)
        line(px(d - 1), py(last_h), px(d), py(h), ink, 1.25)
    if d == 300:
        dot(px(d), py(g), orange, 3.1)
        line(px(d), py(g) + 4, px(d) + 10, py(g) + 18, orange, 0.75)
        label(px(d) + 12, py(g) + 16, "Last match", 8.1, orange, bold=True)
    last_g, last_h = g, h
for x, col, t in [
    (35, teal, "Multiplicative gain"),
    (153, ink, "Log height / time"),
    (269, shade, "Interval I"),
]:
    square(x, 19, 11, 6, col)
    label(x + 15, 19, t, 8)
pdf.showPage()
pdf.save()
