"""Two vector figures for the tests with extra words on translated supports."""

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


pdf = Canvas(str(ROOT / "build/seven-plot.pdf"), pagesize=(460, 183), invariant=True)
pdf.setTitle("Translations surviving the terminal test")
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


rows = [
    r
    for r in load("seven_returns.csv")
    if r["row_quota"] == r["column_quota"] == 4 and r["minimum_size"] == 32
]
label(1, 169, "Incidences with a fixed seven-word history", True, sz=10)
label(459, 169, "Quotas 4 by 4    /    At least 32 copies", col=gray, sz=8.5, end=True)
for x, s, color in [
    (1, "Separate tests", light),
    (124, "Shared size", blue),
    (229, "After joint deletion", teal),
]:
    bar(x, 147, 9, color, 9)
    label(x + 14, 148, s, sz=8.7)
label(459, 148, "Exact count", True, sz=8.7, end=True)
for i in range(4):
    x = 47 + i * 102
    bar(x, 16, 0.7, line, 119)
    label(x, 2, ("0" if i == 0 else str(5 * i) + " million"), col=gray, sz=8.5)
for i, r in enumerate(rows):
    top = 125 - i * 29
    label(1, top - 7, "No. " + str(r["history"]), sz=9)
    for j, (key, color) in enumerate(
        [
            ("single_incidence_bound", light),
            ("joint_size_bound", blue),
            ("stable_incidences", teal),
        ]
    ):
        bar(47, top - j * 7, 102 * r[key] / 5e6, color, 5.5)
    label(459, top - 7, f"{r['stable_incidences']:,}", True, teal, 9, True)
pdf.showPage()

rows = load("six_returns.csv")
label(1, 169, "Pairs of triples added to the same six words", True, sz=10)
label(
    459,
    169,
    "History 1    /    Share of all distinct pairs",
    col=gray,
    sz=8.4,
    end=True,
)
for x, s, color in [
    (1, "Disjoint", teal),
    (97, "One word in common", blue),
    (256, "Two words in common", sand),
]:
    bar(x, 144, 9, color, 9)
    label(x + 14, 145, s, sz=9)
label(1, 119, "Quotas", True, sz=8.5)
label(80, 119, "Min.", True, sz=8.5, end=True)
label(459, 119, "Disjoint", True, sz=8.5, end=True)
for i, j in enumerate((0, 4, 5, 1, 3, 6)):
    r = rows[j]
    assert r["history"] == 1
    t = 105 - 19 * i
    label(1, t - 2, f"{r['row_quota']} by {r['column_quota']}", sz=9)
    label(80, t - 2, str(r["minimum_size"]), sz=9, end=True)
    n = sum(r[k] for k in ("disjoint", "same_one", "same_two"))
    x = 94
    for key, color in [("disjoint", teal), ("same_one", blue), ("same_two", sand)]:
        w = 303 * r[key] / n
        bar(x, t - 4, w, color, 11)
        x += w
    label(459, t - 2, f"{r['disjoint'] / n:.1%}", True, teal, 9, True)
pdf.showPage()
pdf.save()
