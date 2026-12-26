"""Compare aggregate survival rates and draw the four-by-sixteen example."""

import csv
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from terminal_cores import peel, tables

root = Path(__file__).resolve().parents[1]
with (root / "data/terminal_cores.csv").open() as stream:
    data = {(int(r["a"]), int(r["b"])): r for r in csv.DictReader(stream)}

pdf = Canvas(str(root / "build/terminal-plot.pdf"), pagesize=(460, 215), invariant=True)
pdf.setTitle("What survives repeated terminal tests")
pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))
ink, sea, rust, sky, grid = map(
    HexColor, ("#173249", "#006C65", "#B74817", "#496C94", "#D8E3E6")
)
levels = [(1, 1), (1, 2), (2, 1), (2, 2), (2, 3), (3, 3)]
series = [
    ("", "Histories", sky),
    ("_n", "Tuples", sea),
    ("_square", "Ordered pairs", rust),
]


def label(x, y, s, colour=ink, bold=False, center=False):
    pdf.setFillColor(colour)
    pdf.setFont("VeraBold" if bold else "Vera", 8.7)
    if center:
        pdf.drawCentredString(x, y, s)
    else:
        pdf.drawString(x, y, s)


for i, (_, name, col) in enumerate(series):
    x = 83 + i * 101
    pdf.setFillColor(col)
    pdf.rect(x, 195, 9, 9, stroke=0, fill=1)
    label(x + 14, 196, name, col, True)

for j in range(5):
    y = 35 + 35 * j
    pdf.setStrokeColor(grid)
    pdf.setLineWidth(0.65)
    pdf.line(38, y, 455, y)
    label(18, y - 3, f"{25 * j}%", center=True)

for i, ab in enumerate(levels):
    row = data[ab]
    x = 71 + i * 70
    label(x, 21, f"{2 ** ab[0]}  /  {2 ** ab[1]}", bold=ab == (2, 3), center=True)
    for j, (suffix, _, color) in enumerate(series):
        ratio = int(row["stable" + suffix]) / int(row["first" + suffix])
        bar = x + 15 * (j - 1)
        pdf.setFillColor(color)
        pdf.rect(bar - 6, 35, 12, 140 * ratio, fill=1, stroke=0)

label(243, 4, "Choices required in block two  /  block three", center=True)
pdf.showPage()
pdf.setPageSize((460, 253))
table, width = tables()[(7, 16, 25, 34, 38, 49, 68, 75, 78)]
stable = peel(table, 16, 4)[-1]
assert width == 16960408074 and len(table) == 270 and len(stable) == 240
pale = HexColor("#E8EFF3")
for x, text, color in (
    (44, "Survives", sea),
    (165, "Deleted", rust),
    (279, "Fails the bin test", pale),
):
    pdf.setFillColor(color)
    pdf.rect(x, 238, 9, 9, stroke=0, fill=1)
    label(x + 16, 239, text, ink, True)
for j in range(30):
    x = 24 + 13.5 * j
    label(x + 5.5, 216, str(j + 1), center=True)
    for i in range(16):
        y = 199 - 12.2 * i
        if j == 0:
            label(10, y + 1.5, str(i + 1), center=True)
        color = sea if (i, j) in stable else rust if (i, j) in table else pale
        pdf.setFillColor(color)
        pdf.rect(x, y, 11, 10, stroke=0, fill=1)
label(230, 2, "Rows give the second piece. Columns give the third.", center=True)
pdf.save()
