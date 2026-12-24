"""Largest price estimates over the admissible weights at each new length."""

import csv
from collections import defaultdict
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen import canvas

from endpoint_arcs import score

ROOT = Path(__file__).resolve().parents[1]
data = defaultdict(list)
with (ROOT / "data/prefix_bounds.csv").open() as stream:
    rows = csv.reader(stream)
    next(rows)
    for row in rows:
        m, k, a, b, h, bh, n, bits, u = map(int, row)
        data[m].append((1.5 * score(m, a, b, 1, a), 1.5 * score(m, a, b, bh, u)))
assert set(data) == set(range(365, 420))
pdf = canvas.Canvas(
    str(ROOT / "build/endpoint-plot.pdf"), pagesize=(470, 207), invariant=True
)
pdf.setTitle("Upper estimates relative to 45m, in bits")
ink, teal, slate, rule, orange = map(
    HexColor, ["#173249", "#00756E", "#486378", "#CCDCE5", "#B64A0B"]
)


def label(x, y, t, col=slate, size=8, bold=False, center=False):
    pdf.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    pdf.setFillColor(col)
    (pdf.drawCentredString if center else pdf.drawString)(x, y, t)


def line(x1, y1, x2, y2, col, width):
    pdf.setLineWidth(width)
    pdf.setStrokeColor(col)
    pdf.line(x1, y1, x2, y2)


def point(m, v):
    return 31 + (m - 365) * 7.92, 68 + 1.43 * v


label(12, 192, "Largest upper estimate minus 45m, in bits", ink, 9, True)
for y in (-20, 0, 20, 40, 60, 80):
    x1, y1 = point(365, y)
    x2, _ = point(419, y)
    line(x1, y1, x2, y1, rule if y else ink, 0.55 if y else 1.05)
    label(13, y1 - 2.7, str(y), ink if not y else slate, center=True)
for m in (365, 370, 375, 380, 385, 390, 395, 400, 405, 410, 415, 419):
    label(point(m, 0)[0], 27, str(m), center=True)
for p, color, name, legend in [
    (0, orange, "Before grouping by prefixes", 57),
    (1, teal, "With endpoint arcs", 274),
]:
    prev = None
    line(legend, 10, legend + 17, 10, color, 1.15)
    label(legend + 24, 7, name, color, 8.5, True)
    for m in sorted(data):
        x, y = point(m, max(v[p] for v in data[m]))
        if prev:
            line(*prev, x, y, color, 0.85)
        pdf.setFillColor(color)
        pdf.circle(x, y, 1.65, stroke=0, fill=1)
        prev = x, y
pdf.showPage()
pdf.save()
