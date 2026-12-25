"""The smaller joint log gain on each cell of the 19-step example."""

import itertools
from math import log2
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from check_increments import read

pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))
root = Path(__file__).resolve().parents[1]
pdf = Canvas(
    str(root / "build/compatible-plot.pdf"), pagesize=(468, 294), invariant=True
)
pdf.setTitle("Binary and ternary choices at a single endpoint")
ink, slate = map(HexColor, ["#173249", "#435D71"])
colors = list(
    map(HexColor, ["#D76F38", "#F5DFBE", "#D6EAE4", "#89C9C1", "#309991", "#00635E"])
)


def label(x, y, s, align="center", bold=False, size=9):
    pdf.setFillColor(ink if bold else slate)
    pdf.setFont("VeraBold" if bold else "Vera", size)
    {
        "center": pdf.drawCentredString,
        "left": pdf.drawString,
        "right": pdf.drawRightString,
    }[align](x, y, s)


def point(i, j):
    return 40 + 18 * i, 40 + 16 * j


def tile(x, y, c):
    pdf.setFillColor(c)
    pdf.rect(x - 8.6, y - 7.6, 17.2, 15.2, stroke=0, fill=1)


path = []
for i, j, _, x, y, z, w, _, _, _, _, b in read("compatible_grid"):
    value = log2(min(x / y, z / w))
    tile(*point(i, j), colors[sum(value >= bnd for bnd in (0, 1, 3, 5, 7))])
    if b:
        path.append(point(i, j))
for i in range(22):
    label(point(i, 0)[0], 20, str(i), size=8)
for j in range(14):
    label(24, point(0, j)[1] - 3, str(j), "right", size=8)
label(230, 4, "Binary digits exposed", bold=True)
label(31, 270, "Ternary digits exposed", align="left", bold=True)
label(268, 253, "Smaller joint log gain in bits", bold=True, align="left")
for j, txt in enumerate(["Below 0", "0 to 1", "1 to 3", "3 to 5", "5 to 7", "7 to 8"]):
    x, y = 277 + 85 * (j % 2), 230 - 21 * (j // 2)
    tile(x, y, colors[j])
    label(x + 14, y - 3, txt, "left")
pdf.setLineCap(1)
for seq in (path, [(270, 158), (288, 158)]):
    for col, width, radius in [(HexColor("#FFFFFF"), 4.2, 4.1), (ink, 1.9, 2.6)]:
        pdf.setLineWidth(width)
        pdf.setStrokeColor(col)
        pdf.setFillColor(col)
        for a, b in itertools.pairwise(seq):
            pdf.line(*a, *b)
        for xy in seq:
            pdf.circle(*xy, radius, stroke=0, fill=1)
label(300, 155, "Greedy route", "left", bold=True)
pdf.save()
