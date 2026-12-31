"""Two snapshots of one fixed set of anchors. Schematic, not simulation."""

from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

for key, face in [("R", "Vera"), ("B", "VeraBd")]:
    pdfmetrics.registerFont(
        TTFont(key, str(Path(reportlab.__file__).parent / "fonts" / (face + ".ttf")))
    )
navy, teal, gray, light, rule, clay = [
    HexColor(x)
    for x in ("#0E2B42", "#006E63", "#476173", "#EFF4F8", "#99B8BB", "#994621")
]
c = Canvas("common.pdf", pagesize=(488, 152), invariant=True)


def txt(x, y, s, size, col=navy, font="R"):
    c.setFillColor(col)
    c.setFont(font, size)
    c.drawCentredString(x, y, s)


for panel, title, partners in [
    (0, "One marked query", ("a", "b", "c")),
    (250, "Another marked query", ("d", "e", "f")),
]:
    c.setFillColor(light)
    c.roundRect(panel, 2, 238, 147, 6, fill=1, stroke=0)
    txt(panel + 119, 131, title, 10, navy, "B")
    txt(panel + 52, 111, "Fixed starts", 8, teal, "B")
    txt(panel + 182, 111, "Partners", 8, clay, "B")
    for j in range(3):
        for k in range(3):
            c.setStrokeColor(rule)
            c.setLineWidth(0.95)
            c.line(panel + 52, 91 - 30 * j, panel + 182, 91 - 30 * k)
    for x, col, labels in [
        (panel + 52, teal, ["x", "y", "z"]),
        (panel + 182, clay, partners),
    ]:
        for j, s in enumerate(labels):
            c.setFillColor(col)
            c.circle(x, 91 - j * 30, 10, stroke=0, fill=1)
            txt(x, 88 - j * 30, s, 9, HexColor("#ffffff"), "B")
c.save()
