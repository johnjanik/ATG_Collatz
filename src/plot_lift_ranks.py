"""Plot the closing constraint on the nine lift differences."""

import csv
from math import cos, log2, pi, sin
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

root = Path(__file__).resolve().parents[1]
with (root / "data/lift_cycles.csv").open() as f:
    rows = [list(map(int, r)) for r in list(csv.reader(f))[1:]]
pdf = Canvas(str(root / "build/cycle-plot.pdf"), pagesize=(470, 225), invariant=True)
pdf.setTitle("Eight edge tests and the closing constraint")
ink, sea, orange, slate, rule = map(
    HexColor, ["#173249", "#00756E", "#B95417", "#486378", "#CFDDE3"]
)


def label(x, y, text, color=slate, align="left", size=9, bold=False):
    pdf.setFillColor(color)
    pdf.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    {
        "left": pdf.drawString,
        "right": pdf.drawRightString,
        "center": pdf.drawCentredString,
    }[align](x, y, text)


label(2, 212, "Nine windows", ink, bold=True, size=11)
label(2, 195, "One edge per window")
label(2, 182, "Each vertex is a lift")
pts = [
    (65 + 53 * cos(pi / 2 - i * 2 * pi / 9), 109 + 53 * sin(pi / 2 - i * 2 * pi / 9))
    for i in range(9)
]
pdf.setLineWidth(2.5)
for i in range(9):
    pdf.setStrokeColor(orange if i < 8 else sea)
    pdf.line(*pts[i], *pts[(i + 1) % 9])
for i, (x, y) in enumerate(pts):
    pdf.setFillColor(ink)
    pdf.circle(x, y, 9, stroke=0, fill=1)
    label(x, y - 3, str(i + 1), HexColor("#FFFFFF"), "center", 9, True)
label(65, 111, "Sum of steps", ink, "center", 8.7, True)
label(65, 99, "equals zero", ink, "center", 8.7, True)
label(65, 22, "Edge 9 closes the cycle", sea, "center", 9, True)
label(153, 212, "Admissible step lists", ink, size=11, bold=True)
label(466, 212, "log base 2", align="right")
for i, (name, color) in enumerate(
    [("First eight edges", orange), ("All nine, sum zero", sea)]
):
    x = 177 + i * 143
    pdf.setFillColor(color)
    pdf.circle(x, 194, 2.6, stroke=0, fill=1)
    label(x + 7, 191, name, color, bold=True)


def yval(v):
    return 33 + 4 * v


for k in range(0, 37, 6):
    pdf.setLineWidth(0.5)
    pdf.setStrokeColor(rule)
    pdf.line(173, yval(k), 466, yval(k))
    label(168, yval(k) - 3, str(k), align="right", size=8)
for i, (m, *rest, tree, cycle) in enumerate(rows):
    x = 179 + i * 18.7
    pos = [yval(log2(t)) for t in (tree, cycle)]
    pdf.setStrokeColor(slate)
    pdf.setLineWidth(0.9)
    pdf.line(x, pos[1], x, pos[0])
    for y, color in zip(pos, (orange, sea)):
        pdf.setFillColor(color)
        pdf.circle(x, y, 2.8, stroke=0, fill=1)
    if i % 3 == 0:
        label(x, 20, str(m), align="center", size=8)
label(319, 5, "Path length m", align="center")
pdf.showPage()
pdf.save()
