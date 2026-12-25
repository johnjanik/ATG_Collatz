"""Plot the signed sum relative to the sum of absolute products."""

import csv
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

root = Path(__file__).resolve().parents[1]
pdf = Canvas(str(root / "build/shared-plot.pdf"), pagesize=(470, 184), invariant=True)
pdf.setTitle("Relative size of the signed intersection on coarse fibers")
ink, sea, amber, navy, slate, rule = map(
    HexColor, ["#173249", "#00756E", "#AC4B0A", "#365B94", "#486378", "#CFDDE3"]
)
series = {12: [], 14: [], 15: []}
with (root / "data/centered.csv").open() as f:
    for row in list(csv.reader(f))[1:]:
        m, k, h, i, n, count, signed, absolute = map(int, row)
        if m in series:
            series[m].append((i, 1000 * signed / absolute))


def label(x, y, text, color=slate, align="left", size=9, bold=False):
    pdf.setFillColor(color)
    pdf.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    {
        "left": pdf.drawString,
        "right": pdf.drawRightString,
        "center": pdf.drawCentredString,
    }[align](x, y, text)


def x(i):
    return 39 + 38 * i


def y(t):
    return 101 + 18 * t


label(3, 171, "Signed total per 1,000 units of absolute mass", ink, size=10, bold=True)
label(467, 171, "Distinct lifts", align="right")
for t in (3, 2, 1, 0, -1, -2, -3, -4):
    pdf.setStrokeColor(slate if not t else rule)
    pdf.setLineWidth(0.85 if not t else 0.5)
    pdf.line(32, y(t), 391, y(t))
    label(24, y(t) - 3, str(t), align="right")
for i in range(10):
    label(x(i), 14, str(i), align="center")
label(210, 1, "Low bits fixed at centering", align="center")
for m, color in [(12, sea), (14, amber), (15, navy)]:
    prev = None
    pdf.setLineWidth(1.5)
    pdf.setStrokeColor(color)
    pdf.setFillColor(color)
    for i, t in series[m]:
        if prev:
            pdf.line(*prev, x(i), y(t))
        pdf.circle(x(i), y(t), 2.6, stroke=0, fill=1)
        prev = (x(i), y(t))
    pdf.setLineWidth(0.6)
    pdf.setDash(2, 2)
    pdf.line(x(i) + 4, y(t), 394, y(t))
    pdf.setDash()
    label(400, y(t) - 3, f"m = {m}", color, bold=True)
pdf.showPage()
pdf.save()
