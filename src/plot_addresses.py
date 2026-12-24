"""Vector figure for the research note. Requires ReportLab."""

import csv
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen import canvas

root = Path(__file__).resolve().parents[1]
with (root / "data/address_counts.csv").open() as f:
    rows = list(csv.DictReader(f))
width, height = 475, 153
plot = canvas.Canvas(
    str(root / "build/addresses.pdf"), pagesize=(width, height), invariant=True
)
plot.setTitle("Variation in survival counts across the upper m bits")
ink, teal, muted, grid, light = map(
    HexColor, ["#173249", "#00746c", "#486174", "#d6e1e6", "#d9f0ed"]
)


def line(x1, y1, x2, y2, c, w=0.55):
    plot.setLineWidth(w)
    plot.setStrokeColor(c)
    plot.line(x1, y1, x2, y2)


def label(x, y, txt, c=muted, size=8, bold=False, align="left"):
    plot.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    plot.setFillColor(c)
    {
        "left": plot.drawString,
        "center": plot.drawCentredString,
        "right": plot.drawRightString,
    }[align](x, y, txt)


def pos(row, field):
    return 32 + 29.9 * (int(row["m"]) - 8), 24 + 79 * (
        int(row[field]) / float(row["mean"]) - 0.4
    )


for val in (0.5, 0.75, 1.0, 1.25, 1.5, 1.75):
    y = 24 + 79 * (val - 0.4)
    line(32, y, 451, y, grid)
    label(26, y - 2.8, f"{val:.2f}", align="right")
poly = plot.beginPath()
poly.moveTo(*pos(rows[0], "min"))
for row in rows:
    poly.lineTo(*pos(row, "max"))
for row in rows[::-1]:
    poly.lineTo(*pos(row, "min"))
poly.close()
plot.setFillColor(light)
plot.drawPath(poly, fill=1, stroke=0)
line(32, 24 + 79 * 0.6, 451, 24 + 79 * 0.6, muted, 0.7)
for field, color, w in [("min", teal, 0.75), ("max", teal, 0.75), ("h_1", ink, 1.5)]:
    for a, b in zip(rows, rows[1:]):
        line(*pos(a, field), *pos(b, field), color, w)
for row in rows:
    x, y = pos(row, "h_1")
    plot.setFillColor(ink)
    plot.circle(x, y, 1.9, fill=1, stroke=0)
    label(x, 12, row["m"], align="center")
label(460, 12, "m", bold=True)
label(32, 142, "COUNT / MEAN", ink, bold=True)
plot.setFillColor(light)
plot.rect(209, 141, 15, 7, fill=1, stroke=0)
label(229, 141, "Minimum to maximum", teal)
line(343, 144, 359, 144, ink, 1.6)
label(365, 141, "Upper bits equal 1", ink)
plot.showPage()
plot.save()
