"""Plot certified primitive frequency bounds at the two tilts."""

import csv
from math import log10
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

root = Path(__file__).resolve().parents[1]
pdf = Canvas(
    str(root / "build/increments-plot.pdf"), pagesize=(470, 190), invariant=True
)
pdf.setTitle("Certified contribution from new ternary frequencies")
ink, sea, ochre, slate, rule = map(
    HexColor, ["#173249", "#00756E", "#A44C0B", "#486378", "#CFDDE3"]
)
points = {4: [], 6: []}
with (root / "data/primitive_moments.csv").open() as f:
    for row in list(csv.reader(f))[1:]:
        r, q, _, _, a, b, c = map(int, row)
        points[q].append((r, (a + b) / c))


def label(x, y, text, color=slate, align="left", size=9, bold=False):
    pdf.setFillColor(color)
    pdf.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    {
        "left": pdf.drawString,
        "right": pdf.drawRightString,
        "center": pdf.drawCentredString,
    }[align](x, y, text)


def x(j):
    return 58 + (j - 1) * 37


def y(v):
    return 162 + 34 * log10(v)


label(4, 177, "New contribution at each ternary digit", ink, size=10, bold=True)
label(464, 177, "Logarithmic scale", align="right")
pdf.setLineWidth(0.6)
for j in range(5):
    level = 10 ** (-j)
    pdf.setStrokeColor(rule)
    pdf.line(48, y(level), 460, y(level))
    label(41, y(level) - 3, f"{level:g}", align="right")
for j in range(1, 11):
    label(x(j), 12, str(j), align="center")
label(225, 0.9, "Number of ternary digits", align="center")
for q, color in [(4, ochre), (6, sea)]:
    pdf.setLineWidth(1.65)
    pdf.setFillColor(color)
    pdf.setStrokeColor(color)
    prev = None
    for j, val in points[q]:
        px, py = x(j), y(val)
        if prev is not None:
            pdf.line(*prev, px, py)
        pdf.circle(px, py, 2.4, fill=1, stroke=0)
        prev = (px, py)
    label(px + 11, py + 2, f"q = {q}", color, bold=True)
    label(px + 11, py - 9, f"{val:.6f}", color)
pdf.showPage()
pdf.save()
