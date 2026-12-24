"""Two panels with a common scale for the signed L32 norms at (19,12)."""

import csv
import math
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen import canvas

ROOT = Path(__file__).resolve().parents[1]
values = {}
with (ROOT / "data/lifted_profile.csv").open() as f:
    for row in csv.DictReader(f):
        r = {key: int(val) for key, val in row.items()}
        if r["m"] != 19:
            continue
        i, j = r["i"], r["j"]
        for panel, key in enumerate(("projected_sum_32", "residual_sum_32")):
            power = r[key]
            value = (
                0
                if not power
                else 2 ** ((math.log2(power) - j) / 32 + 19)
                / (r["denominator"] * r["X"] * r["Y"])
            )
            assert 0 <= value <= 0.1
            values[panel, j, i] = value

pdf = canvas.Canvas(
    str(ROOT / "build/lift-plot.pdf"), pagesize=(470, 230), invariant=True
)
pdf.setTitle("Effect of averaging over the ternary digits")
ink, slate, gold = map(HexColor, ["#173249", "#435D71", "#DC5800"])
ramp = [HexColor(v) for v in ("#F3F6FA", "#C5EBE2", "#58BDAF", "#007A7F", "#13335B")]


def paint(val):
    p = 4 * math.sqrt(val / 0.1)
    i = min(3, int(p))
    t = p - i
    pdf.setFillColorRGB(
        *(v * (1 - t) + t * w for v, w in zip(ramp[i].rgb(), ramp[i + 1].rgb()))
    )


def label(x, y, text, size=8, bold=False, center=False):
    pdf.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    pdf.setFillColor(ink if bold else slate)
    (pdf.drawCentredString if center else pdf.drawString)(x, y, text)


for panel, title in enumerate(("After averaging", "Residual after subtraction")):
    x = 26 + 234 * panel
    label(x, 216, title, 10, True)
    label(x, 202, "Ternary digits averaged", 8)
    for i in range(14):
        if i % 2 == 0 or i == 13:
            label(x - 12, 54 + 10 * i, str(i), 7.5, center=True)
        for j in range(18):
            paint(values[panel, j, i])
            pdf.rect(x + j * 11, 52 + i * 10, 10.7, 9.7, stroke=0, fill=1)
    for j in range(18):
        if j % 2 == 0 or j == 17:
            label(x + 5 + j * 11, 42, str(j), 7.4, center=True)
        cut = max(0, math.ceil((j - 0.0453 * 19) / math.log2(3)))
        pdf.setStrokeColor(gold)
        pdf.setLineWidth(1.2)
        pdf.rect(x + j * 11 + 0.5, 52 + cut * 10 + 0.5, 9.6, 8.6, stroke=1, fill=0)
    label(x + 99, 29, "Revealed shift bits", 8, center=True)

pdf.setStrokeColor(gold)
pdf.rect(26, 7, 9, 8, stroke=1, fill=0)
label(41, 8, "Cut in Theorem 3")
for i, v in enumerate((0, 0.001, 0.005, 0.01, 0.03, 0.06, 0.1)):
    paint(v)
    pdf.rect(141 + 46 * i, 6, 10, 10, stroke=0, fill=1)
    label(154 + 46 * i, 8, str(v))
pdf.showPage()
pdf.save()
