"""Plot all nine actual lift scores for a common low-depth test address."""

import csv
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))
root = Path(__file__).resolve().parents[1]
with (root / "data/balanced_paths.csv").open() as f:
    rows = [r for r in csv.DictReader(f) if r["u"] == "4204387439860"]
assert len(rows) == 9
pdf = Canvas(str(root / "build/forecast-plot.pdf"), pagesize=(470, 244), invariant=True)
pdf.setTitle("Nine lifts over the same address")
ink, sea, orange, slate, rule = map(
    HexColor, ["#173249", "#00756E", "#B95417", "#486378", "#CFDDE3"]
)


def label(x, y, text, color=slate, align="left", bold=False):
    pdf.setFillColor(color)
    pdf.setFont("VeraBold" if bold else "Vera", 9)
    {
        "left": pdf.drawString,
        "right": pdf.drawRightString,
        "center": pdf.drawCentredString,
    }[align](x, y, text)


def point(x, y, color):
    pdf.setFillColor(color)
    pdf.circle(x, y, 3.4, fill=1, stroke=0)


def location(number):
    return 51 + (number - 10) * 13.8


point(58, 233, sea)
label(68, 230, "Best restart", sea, bold=True)
point(165, 233, orange)
label(175, 230, "From bit zero", orange, bold=True)
label(43, 210, "Lift", ink, "right", True)
label(457, 210, "Start", ink, "right", True)
label(230, 210, "Score in natural log units", slate, "center")
pdf.setStrokeColor(rule)
pdf.setLineWidth(0.7)
for tick in range(10, 36, 5):
    x = location(tick)
    pdf.line(x, 23, x, 201)
    label(x, 9, str(tick), slate, "center")
for i, r in enumerate(rows):
    y = 191 - 20 * i
    x = location(float(r["normalized_min"]))
    x0 = location(float(r["normalized_initial"]))
    label(43, y - 3, r["lift"], ink, "right")
    label(457, y - 3, r["normalized_start"], sea, "right")
    pdf.setLineWidth(1.5)
    pdf.line(x, y, x0, y)
    point(x, y, sea)
    point(x0, y, orange)
pdf.showPage()
pdf.save()
