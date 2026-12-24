"""Draw the exact binary moment changes at length 30 on a logarithmic scale."""

import csv
from math import log2, log10
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

root = Path(__file__).resolve().parents[1]
terms = []
with (root / "data/remainder_branches.csv").open() as stream:
    for row in csv.DictReader(stream):
        if int(row["m"]) == 30 and int(row["level"]) < int(row["n"]):
            a, b, c, d, e = (int(row[x]) for x in ("p0", "p2", "p4", "p6", "p8"))
            assert len(terms) == int(row["level"])
            terms.append(log2((a + 36 * b + 126 * c + 84 * d + 9 * e) / a))
assert len(terms) == 33
pdf = Canvas(str(root / "build/common-plot.pdf"), pagesize=(470, 213), invariant=True)
pdf.setTitle("Change in the log ninth moment at each revealed digit")
ink, sea, orange, rule, slate, mist = map(
    HexColor, ["#173249", "#00756E", "#B64A0B", "#CCDCE5", "#486378", "#EAF5F3"]
)


def label(x, y, s, size=9, color=slate, bold=False, center=False):
    pdf.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    pdf.setFillColor(color)
    (pdf.drawCentredString if center else pdf.drawString)(x, y, s)


def line(x0, y0, x1, y1, color=rule, width=0.6):
    pdf.setStrokeColor(color)
    pdf.setLineWidth(width)
    pdf.line(x0, y0, x1, y1)


def x(i):
    return 52 + 12.45 * i


def y(a):
    return 33 + 25.6 * (log10(a) + 6)


pdf.setFillColor(mist)
pdf.rect(x(29.5), 33, x(32.5) - x(29.5), 157, stroke=0, fill=1)
for j in range(7):
    v = 10 ** (-j)
    line(47, y(v), 457, y(v))
    label(0, y(v) - 3, ("1" if j == 0 else f"{v:.{j}f}"), 8.2)
for i in range(33):
    if i % 4 == 0 or i == 30:
        label(x(i), 19, str(i), 8.5, ink if i == 30 else slate, i == 30, True)
    else:
        line(x(i), 30, x(i), 33)
label(47, 201, "Increase in log moment (bits, logarithmic scale)", 10, ink, True)
label(246, 4, "Revealed low bits before the split", 9, ink, True, True)
label(333, 172, "After 30 bits", 9, orange, True)
line(396, 175, 418, 175, orange, 0.9)
for i, v in enumerate(terms):
    color = sea if i < 30 else orange
    if i:
        line(x(i - 1), y(terms[i - 1]), x(i), y(v), color, 1.4)
    pdf.setFillColor(color)
    pdf.circle(x(i), y(v), 2.25, stroke=0, fill=1)
pdf.showPage()
pdf.save()
