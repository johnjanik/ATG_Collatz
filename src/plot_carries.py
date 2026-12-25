"""Plot off-diagonal counts relative to the carry-free comparison."""

import csv
from math import log10
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

root = Path(__file__).resolve().parents[1]
with (root / "data/terminal_arrays.csv").open() as f:
    rows = [tuple(map(int, row)) for row in list(csv.reader(f))[1:]]
pdf = Canvas(str(root / "build/carry-plot.pdf"), pagesize=(470, 191), invariant=True)
pdf.setTitle("How the terminal quotient affects two-column counts")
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


def height(r):
    return 149 + 39 * log10(r)


label(3, 178, "Two-column count relative to XOR", ink, size=10, bold=True)
label(466, 178, "Different column shifts only", align="right")
for t, c, name in [(47, orange, "Binary projection"), (173, sea, "Exact quotient")]:
    pdf.setFillColor(c)
    pdf.circle(t, 163, 2.7, fill=1, stroke=0)
    label(t + 7, 160, name, c, bold=True)
pdf.setLineWidth(0.6)
for k, v in enumerate(["1", "0.1", "0.01", "0.001"]):
    y = height(10**-k)
    label(34, y - 3, v, align="right")
    pdf.setStrokeColor(rule)
    pdf.line(40, y, 466, y)
for i, (m, k, h, w, n, size, x, y, z, _, _) in enumerate(rows):
    a = 51 + i * 21.2
    pdf.setStrokeColor(slate)
    pdf.setLineWidth(0.9)
    pdf.line(a, height(z / x), a, height(y / x))
    for value, color in [(y, orange), (z, sea)]:
        pdf.setFillColor(color)
        pdf.circle(a, height(value / x), 2.6, fill=1, stroke=0)
    label(a, 16, str(m), size=7.5, align="center")
label(249, 1.5, "Length m, with smaller k first at repeated lengths", align="center")
pdf.showPage()
pdf.save()
