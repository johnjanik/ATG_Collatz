"""Necessary survivor dispersion for a failure at minimum weight."""

from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))

root = Path(__file__).resolve().parents[1]
pdf = Canvas(
    str(root / "build/survivors-plot.pdf"), pagesize=(470, 208), invariant=True
)
pdf.setTitle("Extra agreement required for a large ninth moment")
ink, sea, orange, slate, rule = map(
    HexColor, ["#173249", "#00756E", "#B95417", "#486378", "#CFDDE3"]
)


def label(x, y, text, color=slate, align="left", size=9, bold=False):
    pdf.setFillColor(color)
    pdf.setFont("VeraBold" if bold else "Vera", size)
    {
        "left": pdf.drawString,
        "right": pdf.drawRightString,
        "center": pdf.drawCentredString,
    }[align](x, y, text)


def x(s):
    return 28 + 410 * s / 0.18


def y(value):
    return 35 + 42 * value


def bound(s):
    return 1e4 * max(
        (0.001 + z * 0.000125 / 2 + cost * s) / upper
        for z, cost, upper in [
            (0, 0, 10.465),
            (0.125, 0.02254, 15.538),
            (0.2, 0.03606, 21.910),
        ]
    )


label(0, 196, "Required excess agreement    10,000 V / m", ink, bold=True)
points = [i / 10000 for i in range(1801)]
path = pdf.beginPath()
path.moveTo(x(0), y(0))
for s in points:
    path.lineTo(x(s), y(bound(s)))
path.lineTo(x(0.18), y(0))
path.close()
pdf.setFillColor(HexColor("#DEF1EE"))
pdf.drawPath(path, fill=1, stroke=0)
pdf.setStrokeColor(rule)
pdf.setLineWidth(0.55)
for i in range(4):
    label(19, y(i) - 3, str(i), align="right")
    pdf.line(x(0), y(i), x(0.18), y(i))
for i in range(0, 19, 3):
    label(x(i / 100), 20, f"{i / 100:.2f}", align="center")
    pdf.line(x(i / 100), y(0), x(i / 100), y(3.5))
pdf.setLineWidth(1.9)
pdf.setStrokeColor(sea)
path = pdf.beginPath()
path.moveTo(x(0), y(bound(0)))
for s in points[1:]:
    path.lineTo(x(s), y(bound(s)))
pdf.drawPath(path)
label(x(0.094), y(0.52), "Controlled by the weighted bound", sea, bold=True)
label(x(0.006), y(2.58), "Further estimate needed", orange, bold=True)
label(
    233,
    2,
    "Sum of positive distant-pair contributions per step",
    ink,
    align="center",
    bold=True,
)
pdf.showPage()
pdf.save()
