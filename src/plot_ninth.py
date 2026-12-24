"""Exact ninth moments and the contribution of tuples with nine distinct entries."""

import csv
from collections import Counter
from math import log2, perm
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen import canvas

ROOT = Path(__file__).resolve().parents[1]
mom = Counter()
distinct = Counter()
with (ROOT / "data/entropy_fibers.csv").open() as stream:
    rows = csv.reader(stream)
    next(rows)
    for row in rows:
        m, k, n, h, a, b, c, j, f = map(int, row)
        if m == 41:
            mom[h] += f * j**9
            distinct[h] += f * perm(j, 9)
assert set(mom) == set(range(25, 42))
pdf = canvas.Canvas(
    str(ROOT / "build/ninth-plot.pdf"), pagesize=(470, 223), invariant=True
)
pdf.setTitle("Ninth moments at length 41")
ink, teal, slate, rule, orange, mist = map(
    HexColor, ["#173249", "#00756E", "#486378", "#CCDCE5", "#B64A0B", "#EAF5F3"]
)


def label(x, y, s, col=slate, size=9, bold=False, center=False):
    pdf.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    pdf.setFillColor(col)
    (pdf.drawCentredString if center else pdf.drawString)(x, y, s)


def line(x, y, z, w, color=rule, width=0.6):
    pdf.setStrokeColor(color)
    pdf.setLineWidth(width)
    pdf.line(x, y, z, w)


def point(h, value):
    return 28 + 26.5 * (h - 25), 47 + 2.3 * (value - 20)


x38, _ = point(38, 0)
pdf.setFillColor(mist)
pdf.rect(x38 - 9, 47, 18, 138, stroke=0, fill=1)
for v in range(20, 81, 10):
    x, y = point(25, v)
    line(x, y, 452, y)
    label(12, y - 3, str(v), center=True)
for h in range(25, 42):
    x, y = point(h, 20)
    label(x, 32, str(h), ink if h == 38 else slate, 8.5, h == 38, True)
label(28, 202, "Log of the count, in bits", ink, 10, True)
label(x38, 192, "Entropy depth", teal, 8.5, True, True)
for d, color, caption, base in [
    (mom, teal, "All ordered tuples", 28),
    (distinct, orange, "Nine distinct endpoints", 167),
]:
    line(base, 11, base + 17, 11, color, 1.4)
    label(base + 23, 8, caption, color, 8.5, True)
    prev = None
    for h in sorted(d):
        if not d[h]:
            continue
        x, y = point(h, log2(d[h]))
        if prev:
            line(*prev, x, y, color, 1.25)
        pdf.setFillColor(color)
        pdf.circle(x, y, 2.3, stroke=0, fill=1)
        prev = x, y
label(228, 52, "Zero at every depth from 33", orange, 8.5, True)
label(385, 8, "Depth h", ink, 9, True)
pdf.showPage()
pdf.save()
