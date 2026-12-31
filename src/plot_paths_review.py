"""Draw the running furniture and the two mathematical diagrams."""

from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

OUT = Path("build")
OUT.mkdir(exist_ok=True)
for key, face in [("B", "VeraBd"), ("R", "Vera")]:
    pdfmetrics.registerFont(
        TTFont(key, str(Path(reportlab.__file__).parent / "fonts" / (face + ".ttf")))
    )
navy, teal, ink, muted, border, pale, sky, white, rust = [
    HexColor(s)
    for s in (
        "#0E2B42",
        "#006E63",
        "#0D3045",
        "#476173",
        "#BCD0D8",
        "#E6F4F1",
        "#EFF4F8",
        "#FFFFFF",
        "#994621",
    )
]


def txt(c, x, y, s, size, color=ink, font="R", align=0):
    c.setFillColor(color)
    c.setFont(font, size)
    [c.drawString, c.drawCentredString, c.drawRightString][align](x, y, s)


def panel(c, x, y, w, h, color):
    c.setFillColor(color)
    c.rect(x, y, w, h, stroke=0, fill=1)


def line(c, x, y, x2, y2, color=border, width=0.6):
    c.setStrokeColor(color)
    c.setLineWidth(width)
    c.line(x, y, x2, y2)


frames = Canvas(str(OUT / "frames.pdf"), pagesize=(612, 792), invariant=True)
sections = [
    "REVIEW",
    "PATH B",
    "PATH B",
    "PATH A",
    "PATH A",
    "GROWING HORIZON",
    "RESEARCH PRIORITIES",
]
for j, section in enumerate(sections, 1):
    c = frames
    panel(c, 62, 747, 17, 3, teal)
    txt(c, 87, 744, "ATG   /   COLLATZ", 9, teal, "B")
    txt(c, 550, 744, "RESPONSE TO CLAUDE’S CRITIQUE", 8.4, muted, "B", 2)
    line(c, 62, 733, 550, 733)
    txt(c, 62, 709, section, 8.6, teal, "B")
    for i in range(1, 8):
        panel(c, 452 + 14 * (i - 1), 711, 11, 2.5, teal if i == j else border)
    line(c, 62, 47, 550, 47)
    txt(
        c,
        62,
        30,
        "Arithmetic Tensor Geometry     /     Four-block continuation",
        8.4,
        muted,
    )
    txt(c, 550, 30, f"{j}    /    7", 9, teal, "B", 2)
    c.showPage()
frames.save()

c = Canvas(str(OUT / "diagrams.pdf"), pagesize=(488, 88), invariant=True)
txt(c, 0, 77, "A cut chosen from the recorded weights", 10, ink, "B")
panel(c, 2, 27, 163, 30, sky)
panel(c, 165, 27, 321, 30, pale)
txt(c, 83.5, 39, "Continuation prefix", 9, navy, "B", 1)
txt(c, 325, 39, "Remaining suffix", 9, teal, "B", 1)
line(c, 165, 21, 165, 64, rust, 1.3)
txt(c, 2, 11, "Y", 9, ink, "B")
txt(c, 165, 8, "last cut below the threshold", 8.2, rust, "B", 1)
txt(c, 486, 11, "Z", 9, ink, "B", 2)
txt(c, 488, 77, "schematic", 8.5, muted, "R", 2)
c.showPage()
c.setPageSize((488, 73))
panel(c, 0, 0, 488, 73, sky)
txt(c, 12, 55, "Before step i", 9, teal, "B")
txt(c, 204, 55, "Step i", 9, teal, "B")
txt(c, 343, 55, "After step i", 9, teal, "B")
for x in (187, 327):
    line(c, x, 10, x, 63)
for x, word1, word2 in [
    (12, "Fix the count of earlier marks", "and the binomial weight."),
    (204, "Read the actual bit", "and phase bin."),
    (343, "Determine this mark.", "Update the count."),
]:
    txt(c, x, 35, word1, 9)
    txt(c, x, 20, word2, 9)
c.showPage()
c.save()
