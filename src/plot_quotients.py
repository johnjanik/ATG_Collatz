"""Comparison of joint counts and bounds from grouped lift norms."""

from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))

root = Path(__file__).resolve().parents[1]
pdf = Canvas(str(root / "build/quotient-plot.pdf"), pagesize=(470, 142), invariant=True)
pdf.setTitle("Same lifts in groups of up to four blocks")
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


def xcoord(rate):
    return 181 + 1340 * rate


label(1, 130, "Maximum group size", ink, bold=True)
label(160, 130, "Binary exponent per step", ink, bold=True)
pdf.setStrokeColor(rule)
pdf.setLineWidth(0.55)
for j in range(-1, 5):
    x = xcoord(j / 20)
    pdf.line(x, 24, x, 119)
    label(x, 14, f"{j / 20:.2f}", align="center", size=8)
rows = [
    (-0.06035, 0.18998),
    (-0.06800, 0.10155),
    (-0.05569, 0.04564),
    (-0.03255, 0.01237),
]
for i, (low, high) in enumerate(rows, 1):
    y = 130 - 24 * i
    label(1, y - 3, f"{i} block" + ("s" if i > 1 else ""), ink, size=9)
    for rate, color in ((low, sea), (high, orange)):
        pdf.setFillColor(color)
        pdf.rect(xcoord(min(0, rate)), y - 5, 1340 * abs(rate), 10, fill=1, stroke=0)
pdf.setStrokeColor(ink)
pdf.setLineWidth(0.9)
pdf.setDash(2, 1.7)
pdf.line(xcoord(0.001), 24, xcoord(0.001), 119)
label(1, 3, "Joint upper bound", sea, bold=True, size=8)
label(125, 3, "Target 0.001 (dashed)", ink, bold=True, size=8)
label(266, 3, "Lower bound on the grouped estimate", orange, bold=True, size=8)
pdf.showPage()
pdf.save()
