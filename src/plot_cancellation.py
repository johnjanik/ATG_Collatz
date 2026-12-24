"""Plot the signed and unsigned counts from the same shift prefixes."""

import csv
from math import log10
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen import canvas

ROOT = Path(__file__).resolve().parents[1]
with (ROOT / "data/signed_profile.csv").open() as f:
    rows = [r for r in csv.DictReader(f) if r["m"] == "30"]
assert all(int(rows[-1][key]) == 0 for key in ("unsigned_sum", "abs_sum", "sum_32"))
base = int(rows[0]["unsigned_sum"])
assert base == 1900411 * 14048738

pdf = canvas.Canvas(
    str(ROOT / "build/cancellation-plot.pdf"), pagesize=(470, 166), invariant=True
)
pdf.setTitle("Signed and unsigned differences at m=30, k=19")
ink, teal, ochre, grey, rule = map(
    HexColor, ["#173249", "#00776F", "#A14E12", "#475E71", "#CDDEE2"]
)


def label(x, y, text, color=grey, bold=False, right=False):
    pdf.setFillColor(color)
    pdf.setFont("Helvetica-Bold" if bold else "Helvetica", 8.5)
    (pdf.drawRightString if right else pdf.drawString)(x, y, text)


def line(x, y, xx, yy, color, size):
    pdf.setStrokeColor(color)
    pdf.setLineWidth(size)
    pdf.line(x, y, xx, yy)


for i, name in enumerate(("1", "0.1", "0.01", "0.001", "0.0001")):
    y = 143 - 28 * i
    line(42, y, 382, y, rule, 0.55)
    label(35, y - 3, name, right=True)

for j in range(0, 29, 4):
    label(42 + 12 * j - 2, 17, str(j))
label(144, 3, "Revealed low bits of the shift", ink, True)
for key, color, name in [
    ("unsigned_sum", ochre, "Before signs"),
    ("sum_32", ink, "Signed L32"),
    ("abs_sum", teal, "Signed L1"),
]:
    prev = None
    for j, row in enumerate(rows[:-1]):
        value = int(row[key])
        exponent = (
            (log10(value) + 31 * j * log10(2)) / 32 if key == "sum_32" else log10(value)
        )
        x, y = 42 + 12 * j, 143 + 28 * (exponent - log10(base))
        if prev:
            line(*prev, x, y, color, 1.4)
        pdf.setFillColor(color)
        pdf.circle(x, y, 1.55, fill=1, stroke=0)
        prev = (x, y)
    label(388, y - 2.7, name, color, True)
label(42, 156, "Size relative to the mean rank", ink, True)
pdf.showPage()
pdf.save()
