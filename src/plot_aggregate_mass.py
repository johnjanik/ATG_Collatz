"""Percentages under the paired-reference law. Requires ReportLab."""

import csv
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

fonts = Path(reportlab.__file__).resolve().parent / "fonts"
pdfmetrics.registerFont(TTFont("Vera", str(fonts / "Vera.ttf")))
pdfmetrics.registerFont(TTFont("Vera-Bold", str(fonts / "VeraBd.ttf")))

root = Path(__file__).resolve().parents[1]
with (root / "data/aggregate_mass.csv").open() as f:
    rows = [row for row in csv.DictReader(f)
            if row["inverse_t"] == "100" and row["withheld"] == "1"]
assert [r["line"] for r in rows] == list("1234")
c = canvas.Canvas(str(root / "build/mass-profiles.pdf"), pagesize=(476, 232),
                  invariant=True)
c.setTitle("Probability of passing common ranks on the same three draws")
ink, teal, copper, grey, grid = map(HexColor, [
    "#173249", "#006C65", "#B75223", "#435D71", "#D5E1E5"])
items = [("core", "Common tests", ink), ("type_ii", "Type II", teal),
         ("both_predict", "Both predict", copper)]


def label(x, y, text, color=grey, size=9, bold=False):
    c.setFont("Vera-Bold" if bold else "Vera", size)
    c.setFillColor(color)
    c.drawString(x, y, text)


for x, (_, name, color) in zip((48, 161, 245), items):
    c.setFillColor(color)
    c.rect(x, 221, 8, 8, fill=1, stroke=0)
    label(x+13, 221, name, color, bold=True)

for start, title, ending, limit in ((48, "At least one rank", "", 20),
                                    (277, "At least two ranks", "_ge2", 3)):
    label(start, 198, title, ink, 11, True)
    for i in range(5):
        x = start+37.5*i
        c.setStrokeColor(grid)
        c.setLineWidth(.5)
        c.line(x, 16, x, 188)
        label(x-3, 4, f"{i*limit/4:g}%", size=8)
    for i, row in enumerate(rows):
        y = 179-43*i
        if not ending:
            label(1, y-11, "Graph " + row["line"], ink, 9, True)
        for j, (field, _, color) in enumerate(items):
            n = int(row[field + ending])/10**10
            width = n*150/limit
            c.setFillColor(color)
            if n:
                c.rect(start, y-11*j, max(.35, width), 7, fill=1, stroke=0)
            text = f"{n:.3f}%" if n >= .001 else ("<.001%" if n else "0")
            label(start+width+4, y-11*j, text, color, 8.2)
c.showPage()
c.save()
