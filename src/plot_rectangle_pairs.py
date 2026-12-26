"""Compare compatibility and multiplicity of pairs on complete rectangles."""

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


pdf = Canvas(
    str(ROOT / "build/rectangle-plot.pdf"), pagesize=(460, 183), invariant=True
)
pdf.setTitle("Completing the same rectangle")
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


rows = [r for r in load("rectangle_pairs.csv") if r["rows"] == r["columns"] == 6]
label(1, 169, "Pairs at the root with no common rectangle", True, sz=10)
label(459, 169, "Six choices in each tail direction", col=gray, end=True, sz=8)
for x, name, color in [(104, "Shared", blue), (286, "Disjoint", teal)]:
    label(x, 145, name, True, col=color)
    label(x + 166, 145, "Share lost", end=True, col=gray, sz=8)
label(1, 145, "History", True)
label(55, 145, "M", True)
for i, r in enumerate(rows):
    y = 129 - 13 * i - 6 * (i // 5)
    label(10, y, str(r["history"]), sz=8.5)
    label(74, y, str(r["size"]), end=True, sz=8.5)
    for x, num, den, color in [
        (104, r["incompatible_meet"], r["root_one"] + r["root_two"], blue),
        (286, r["incompatible_disjoint"], r["root_disjoint"], teal),
    ]:
        if den:
            bar(x, y + 1, 120, line, 5)
            bar(x, y + 1, 120 * num / den, color, 5)
        label(
            x + 166,
            y,
            f"{num / den:.1%}" if den else "None",
            col=color,
            end=True,
            sz=8.5,
        )
pdf.showPage()

label(1, 169, "Pairs on a common rectangle", True, sz=10)
label(
    459,
    169,
    "History 1    /    Six choices in each direction",
    col=gray,
    sz=8.5,
    end=True,
)
for x, name, color in [
    (46, "Disjoint", teal),
    (154, "One word in common", blue),
    (302, "Two words in common", sand),
]:
    bar(x, 148, 9, color, 9)
    label(x + 14, 149, name, sz=8.5)
label(1, 125, "M", True)
label(46, 125, "Share of the rectangle count", True)
label(458, 125, "Disjoint pairs", end=True, sz=8.7, bold=True)
for i, r in enumerate(rows[:5]):
    y = 103 - 23 * i
    label(1, y, str(r["size"]), sz=9)
    values = [r[k] for k in ("face_disjoint", "face_one", "face_two")]
    x = 46
    for n, col in zip(values, (teal, blue, sand)):
        width = 308 * n / sum(values)
        bar(x, y - 2, width, col, 11)
        x += width
    label(458, y, f"{values[0]:,}", True, col=teal, sz=9, end=True)
pdf.save()
