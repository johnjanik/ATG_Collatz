"""Midpoint profile lower bound and upper bound on the exact ninth moment."""

from math import log2
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

root = Path(__file__).resolve().parents[1]
pdf = Canvas(str(root / "build/height-plot.pdf"), pagesize=(470, 208), invariant=True)
pdf.setTitle("A midpoint cut can overcount exponentially")
ink, sea, orange, slate, rule = map(
    HexColor, ["#173249", "#00756E", "#B95417", "#486378", "#CFDDE3"]
)


def label(x, y, text, color=slate, align="left", size=9, bold=False):
    pdf.setFillColor(color)
    pdf.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    {
        "left": pdf.drawString,
        "right": pdf.drawRightString,
        "center": pdf.drawCentredString,
    }[align](x, y, text)


def entropy(v):
    return -v * log2(v) - (1 - v) * log2(1 - v)


def lower(z):
    p = 1 / log2(3)
    return 4 * z - 4.5 * (2 * entropy(p) - entropy(p * (1 + z)) - entropy(p * (1 - z)))


def xcoord(z):
    return 33 + 425 * z / 0.34


def ycoord(v):
    return 34 + 365 * v


label(0, 196, "Exponent per step after division by N", ink, bold=True, size=10)
pdf.setLineWidth(0.55)
for i in range(5):
    y = ycoord(i / 10)
    pdf.setStrokeColor(rule)
    pdf.line(33, y, 458, y)
    label(25, y - 3, f"{i / 10:.1f}", align="right")
for i in range(7):
    x = xcoord(i / 20)
    label(x, 19, f"{i / 20:.2f}", align="center")

pdf.setStrokeColor(sea)
pdf.setLineWidth(1.5)
pdf.setDash(5, 3)
y = ycoord(0.289)
pdf.line(33, y, 458, y)
pdf.setDash()
label(37, y + 5, "Exact upper bound", sea, bold=True)
label(457, y + 5, "0.289", sea, bold=True, align="right")
pdf.setStrokeColor(orange)
pdf.setLineWidth(2)
path = pdf.beginPath()
path.moveTo(xcoord(0), ycoord(0))
for i in range(1, 341):
    path.lineTo(xcoord(i / 1000), ycoord(lower(i / 1000)))
pdf.drawPath(path)
x, y = xcoord(0.175), ycoord(lower(0.175))
pdf.setFillColor(orange)
pdf.circle(x, y, 3.1, fill=1, stroke=0)
label(x, y + 6, "0.3561", orange, "center", 9, True)
label(250, 102, "Product lower bound", orange, "center", 10, True)
label(250, 86, "The curve uses a single profile at each slope.", slate, "center", 9)
label(
    244,
    2,
    "Change in height per step on the first half of the word",
    ink,
    "center",
    9,
    True,
)
pdf.showPage()
pdf.save()
