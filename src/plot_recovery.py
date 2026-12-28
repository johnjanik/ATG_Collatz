"""Vector figures for the area and recovery estimates."""

import csv
from math import log2
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from island import ROOT, path

fonts = Path(reportlab.__file__).resolve().parent / "fonts"
for face in ("Vera", "VeraBd"):
    pdfmetrics.registerFont(TTFont(face, str(fonts / (face + ".ttf"))))
ink, teal, orange, grid, pale, slate, shade = map(
    HexColor,
    ["#173249", "#006C65", "#BD461C", "#CDDAE3", "#EAF4F3", "#465C6C", "#FBE5D6"],
)
pdf = Canvas(
    str(ROOT / "build/recovery-figures.pdf"), pagesize=(476, 259), invariant=True
)
pdf.setTitle("The area lower bound and a measured recovery")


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


def axes(x, y, w, h, lo, hi, ymax, xt, yt, xlabel, ylabel):
    def px(i):
        return x + w * (i - lo) / (hi - lo)

    def py(j):
        return y + h * j / ymax

    pdf.setFillColor(pale)
    pdf.rect(x, y, w, h, stroke=0, fill=1)
    for a in xt:
        line(px(a), y, px(a), y + h)
        label(px(a), y - 12, a, 8, align="center")
    for a in yt:
        line(x, py(a), x + w, py(a))
        label(x - 6, py(a) - 3, a, 8, align="right")
    label(x + w / 2, y - 30, xlabel, 8.8, align="center")
    label(x, y + h + 8, ylabel, 8.6)
    return px, py


label(
    30,
    239,
    "The area seen by counting cells and by sampling starts",
    11.3,
    ink,
    bold=True,
)
x, y = axes(
    32,
    53,
    429,
    159,
    0,
    5,
    2.6,
    [0, 1, 2, 3, 4, 5],
    [0, 0.5, 1, 1.5, 2, 2.5],
    "Divisions divided by log2 N",
    "Odd steps divided by log2 N",
)
alpha = log2(3)
speed = 1 / (1 - alpha / 2)
points = [(0, 0), (1, 0), (speed, speed / 2)]
a = pdf.beginPath()
a.moveTo(x(0), y(0))
for u, v in points[1:]:
    a.lineTo(x(u), y(v))
a.close()
pdf.setFillColor(orange)
pdf.drawPath(a, fill=1, stroke=0)
line(x(0), y(0), x(speed), y(speed / 2), teal, 2)
pdf.setFillColor(teal)
pdf.circle(x(speed), y(speed / 2), 2.8, fill=1, stroke=0)
label(x(4.69), y(2.42), "Typical endpoint", 9, teal, align="right", bold=True)
label(50, 158, "Paths to 1 occupy", 9, orange, bold=True)
label(50, 145, "the entire triangle", 9, orange, bold=True)
line(118, 136, x(1.46), y(0.54), orange, 0.8)
label(319, 98, "Typical path to 1", 9.5, teal, bold=True)
line(312, 105, x(3.06), y(1.53), teal, 0.8)
label(
    32,
    3,
    "Limiting coordinates near the origin. The full square has side 20 in these units.",
    8.9,
)
pdf.showPage()

seed = 36211143151
seq = list(path(seed))
assert (702, 425, 103) in seq and (732, 448, 9232) in seq
assert seq[-1] == (757, 456, 2)
label(
    27, 239, "Recovery from 103 on the path from 36,211,143,151", 11.5, ink, bold=True
)
for zoom in [False, True]:
    first = 690 if zoom else 0
    x, y = axes(
        279 if zoom else 26,
        54,
        183 if zoom else 211,
        152,
        first,
        760 if zoom else 795,
        16 if zoom else 52,
        [690, 710, 731, 750] if zoom else [0, 200, 400, 600, 760],
        [0, 4, 8, 12, 16] if zoom else [0, 10, 20, 30, 40, 50],
        "Divisions near the strip" if zoom else "Divisions along the full path",
        "Height in bits",
    )
    pdf.setFillColor(shade)
    pdf.rect(
        x(731), y(0), x(758) - x(731), y(16 if zoom else 52) - y(0), fill=1, stroke=0
    )
    line(x(731), y(0), x(731), y(16 if zoom else 52), orange, 0.6)
    last = None
    for e, o, v in seq + [(758, 456, 1)]:
        if e < first:
            continue
        point = x(e), y(log2(v))
        if last:
            line(*last, *point, orange if e >= 731 else teal, 1 if zoom else 0.68)
        last = point
    if zoom:
        for e, v, col in [(702, 103, teal), (732, 9232, orange)]:
            pdf.setFillColor(col)
            pdf.circle(x(e), y(log2(v)), 2.5, fill=1, stroke=0)
        label(x(702), y(103) - 13, "103", 9, teal, align="center", bold=True)
        label(x(732), y(9232) + 6, "9,232", 9, orange, align="center", bold=True)
    else:
        label(x(52), y(5), "Start", 9, teal, bold=True)
        line(x(46), y(6.3), x(0), y(log2(seed)), teal, 0.7)
label(
    26,
    3,
    "The shaded interval begins at division 731. The right panel changes both axis scales.",
    8.9,
)
pdf.showPage()
# Actual occupied cells of the 729 strip, grouped by a suffix family.
with (ROOT / "data/recovery_covers.csv").open() as f:
    first_cover = next(csv.DictReader(f))
source = int(first_cover["source_1"])
with (ROOT / "data/recovery_witnesses.csv").open() as f:
    links = [(int(row["source"]), int(row["member"])) for row in csv.DictReader(f)]


def cells(inputs):
    return {(e - 729, o) for n in inputs for e, o, _ in path(n) if e >= 729}


single = cells([source])
family = cells({n for a, n in links if a == source})
occupied = cells({a for a, _ in links})
assert single <= family <= occupied and (len(single), len(family), len(occupied)) == (
    51,
    196,
    251,
)
label(
    28,
    239,
    "How much of the 729 island comes from one recorded path?",
    11.3,
    ink,
    bold=True,
)
label(29, 215, "Odd steps", 9)
left, bottom, cell = 30, 35, 7.25
familycolor = HexColor("#36A99D")
for e in range(38):
    for w in range(438, 462):
        pos = (e, w)
        fill = (
            ink
            if pos in single
            else familycolor
            if pos in family
            else orange
            if pos in occupied
            else pale
        )
        pdf.setFillColor(fill)
        pdf.rect(
            left + e * cell,
            bottom + (w - 438) * cell,
            cell - 0.53,
            cell - 0.53,
            fill=1,
            stroke=0,
        )
for e in [0, 5, 10, 15, 20, 25, 30, 37]:
    label(left + (e + 0.5) * cell, bottom - 12, e, 8, align="center")
for w in [438, 442, 446, 450, 454, 458, 461]:
    label(left - 5, bottom + (w - 438 + 0.5) * cell - 3, w, 8, align="right")
label(left + 19 * cell, 5, "Divisions since the first wrap", 9, align="center")
for y0, color, count, title in [
    (187, ink, 51, "On the source path"),
    (142, familycolor, 145, "Added by its suffixes"),
    (97, orange, 55, "Outside that family"),
]:
    pdf.setFillColor(color)
    pdf.rect(325, y0, 10, 10, fill=1, stroke=0)
    label(342, y0, count, 12, ink, bold=True)
    label(325, y0 - 15, title, 9)
label(325, 42, "196 of 251 cells", 11, teal, bold=True)
label(325, 26, "17 starts in the family", 9)
pdf.showPage()
pdf.save()
