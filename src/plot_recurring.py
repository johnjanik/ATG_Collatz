"""Display the actual ratio for each of the 220 recurring nine-hit patterns."""

import csv
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

root = Path(__file__).resolve().parents[1]
with (root / "data/recurring_scores.csv").open() as source:
    rows = sorted(
        (int(row["ratio_e6"]) / 1e12, int(row["fixed"]))
        for row in csv.DictReader(source)
    )
assert len(rows) == 220
pdf = Canvas(
    str(root / "build/recurring-plot.pdf"), pagesize=(465, 175), invariant=True
)
pdf.setTitle("One signed pattern, three selected anchors")
pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))
ink, teal, rust, grid, muted = map(
    HexColor, ("#173249", "#006C65", "#B84815", "#CEDBDE", "#435D71")
)


def label(x, y, txt, color=ink, bold=False, size=8.6):
    pdf.setFont("VeraBold" if bold else "Vera", size)
    pdf.setFillColor(color)
    pdf.drawString(x, y, txt)


def ordinate(value):
    return 31 + (value - 2) * 19


label(0, 158, "Unrestricted weight / selected weight, in millions", ink, True, 10.5)
for i in range(2, 8):
    label(5, ordinate(i) - 3, str(i), muted)
    pdf.setLineWidth(0.5)
    pdf.setStrokeColor(grid)
    pdf.line(19, ordinate(i), 451, ordinate(i))
for i, (ratio, count) in enumerate(rows):
    x = 20 + i * 431 / 219
    pdf.setFillColor(teal if count == 6 else rust)
    pdf.circle(x, ordinate(ratio), 1.5, fill=1, stroke=0)
for i, t in enumerate(["6 starts of weight 14 in every slot", "7 such starts"]):
    c = teal if i == 0 else rust
    pdf.setFillColor(c)
    pdf.circle(26 + i * 182, 132, 2.2, fill=1, stroke=0)
    label(32 + i * 182, 129, t, c)
label(15, 15, "1", muted)
label(439, 15, "220", muted)
label(135, 6, "Nine-hit patterns in order of increasing ratio", muted)
label(341, 39, "Median 3.45 million", ink, True)
pdf.setStrokeColor(ink)
pdf.setLineWidth(0.6)
pdf.line(236, ordinate(3.4507) - 4, 252, 43)
pdf.line(252, 43, 336, 43)
pdf.save()
