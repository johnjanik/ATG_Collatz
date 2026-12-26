"""Compare upper counts and actual common support in the two-axis experiment."""

import csv
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

root = Path(__file__).resolve().parents[1]
with (root / "data/grid_capacity.csv").open() as handle:
    rows = [
        row
        for row in csv.DictReader(handle)
        if row["m"] == "30" and row["bits"] == "5" and row["need_y"] != "1"
    ]
assert len(rows) == 2
pdf = Canvas(str(root / "build/grid-plot.pdf"), pagesize=(466, 190), invariant=True)
pdf.setTitle("Counting the same ordered nines at every corner")
pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))
ink, gray, light, blue, sea, sand, line = map(
    HexColor,
    ("#173249", "#516879", "#ADC6D6", "#587FAA", "#006C65", "#BC531D", "#DDE6EC"),
)


def label(x, y, s, bold=False, color=ink, size=9, right=False):
    pdf.setFillColor(color)
    pdf.setFont("VeraBold" if bold else "Vera", size)
    (pdf.drawRightString if right else pdf.drawString)(x, y, s)


label(1, 177, "Ordered base nines in millions", True, size=10)
label(462, 177, "m = 30    /    17 to 32 words per bin", color=gray, right=True)
for i in range(2):
    top = 151 - 86 * i
    row = rows[i]
    label(1, top, "(1, " + row["need_y"] + ")", True, color=sea)
    for k, (name, col, color) in enumerate(
        [
            ("Fixed tests", "static_bound", light),
            ("Adaptive", "adaptive_bound", blue),
            ("Trimmed", "trimmed_bound", sand),
            ("Exact", "supported_nines", sea),
        ]
    ):
        value = int(row[col]) / 1e6
        y = top - 16 * k
        label(58, y, name, bold=k == 3)
        pdf.setFillColor(color)
        pdf.rect(129, y - 1, 262 * value / 1400, 9, stroke=0, fill=1)
        label(461, y, format(value, ",.2f") if value else "0", right=True, bold=k == 3)
pdf.setStrokeColor(line)
pdf.line(1, 90, 464, 90)
pdf.showPage()
pdf.save()
