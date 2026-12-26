"""Compare the fraction of pairs with exact multiword relations."""

import csv
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parents[1]


def load(name):
    with (ROOT / "data" / name).open() as stream:
        return [{k: int(v) for k, v in row.items()} for row in csv.DictReader(stream)]


pdf = Canvas(str(ROOT / "build/forms-plot.pdf"), pagesize=(460, 183), invariant=True)
pdf.setTitle("Exact relations among disjoint triples")
pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))
ink, gray, blue, teal, light, sand, line = map(
    HexColor,
    ("#173249", "#516879", "#5479A1", "#006C65", "#AFC6D7", "#C56B32", "#DAE6EC"),
)


def label(x, y, s, bold=False, col=ink, sz=9, end=False):
    pdf.setFont("VeraBold" if bold else "Vera", sz)
    pdf.setFillColor(col)
    (pdf.drawRightString if end else pdf.drawString)(x, y, s)


def bar(x, y, width, color, h=11):
    pdf.setFillColor(color)
    pdf.rect(x, y, width, h, stroke=0, fill=1)


data = load("triple_forms.csv")
rows = [
    r
    for r in data
    if r["history"] == 1
    and r["rows"] == r["columns"] == 6
    and r["minimum"] in (240, 320, 440)
]
label(1, 169, "Share of disjoint rectangle pairs with an equality", True, sz=10)
label(459, 169, "History 1", col=gray, end=True, sz=9)
bar(1, 146, 9, teal, 9)
label(15, 147, "Only equal normals", sz=8.5)
bar(143, 146, 9, blue, 9)
label(157, 147, "At least one unequal pair of normals", sz=8.5)
label(0, 125, "Band", True, sz=8.5)
label(44, 125, "Height", True, sz=8.5)
label(458, 125, "Total", True, sz=8.5, end=True)
for j in range(5):
    x = 98 + 76 * j
    label(x + 6, 125, f"{2.5 * j:g}%", sz=8, col=gray, end=True)
    bar(x, 2, 0.45, line, 117)
for i, r in enumerate(rows):
    y = 109 - 11 * i - 7 * (i // 3)
    label(6, y, str(r["minimum"]), sz=8.4, bold=not i % 3)
    label(56, y, str(r["height"]), sz=8.4)
    a = r["related_faces"] / r["disjoint"]
    b = r["unbalanced"] / r["disjoint"]
    assert a <= 0.1
    bar(98, y + 0.4, 3040 * (a - b), teal, 6)
    bar(98 + 3040 * (a - b), y + 0.4, 3040 * b, blue, 6)
    label(458, y, f"{a:.2%}", True, sz=8.4, end=True)
pdf.save()
