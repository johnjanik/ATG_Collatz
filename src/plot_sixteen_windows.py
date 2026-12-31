"""Vector plots for the same-start study."""

import csv
import itertools
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

for tag, name in [("R", "Vera"), ("B", "VeraBd")]:
    pdfmetrics.registerFont(
        TTFont(tag, str(Path(reportlab.__file__).parent / "fonts" / (name + ".ttf")))
    )
ink, teal, red, guide, grey, light = [
    HexColor(x)
    for x in ("#0E2B42", "#006E63", "#AB4114", "#C5D6DE", "#476173", "#ECF6F5")
]
c = Canvas("build/sixteen-windows/figures.pdf", pagesize=(488, 233), invariant=True)


def label(x, y, s, size=9, col=grey, align="mid", font="R"):
    c.setFillColor(col)
    c.setFont(font, size)
    {"mid": c.drawCentredString, "left": c.drawString, "right": c.drawRightString}[
        align
    ](x, y, s)


def line(x1, y1, x2, y2, color=guide, width=0.55):
    c.setStrokeColor(color)
    c.setLineWidth(width)
    c.line(x1, y1, x2, y2)


def dot(x, y, col, r=3):
    c.setFillColor(col)
    c.circle(x, y, r, stroke=0, fill=1)


with open("data/sixteen-windows/distribution.csv") as f:
    dist = [
        d
        for d in csv.DictReader(f)
        if d["type"] == "1" and d["threshold"] == "100000" and d["part"] == "all"
    ]
label(
    0,
    219,
    "Share reaching at least the indicated number of windows",
    11,
    ink,
    "left",
    "B",
)
for j, gate in enumerate(["free", "active"]):
    offset = j * 244

    def x(n, offset=offset):
        return offset + 32 + 201 * n / 24

    def y(p):
        return 34 + 148 * p

    c.setFillColor(light)
    c.rect(x(16), y(0), x(24) - x(16), 148, stroke=0, fill=1)
    label(
        offset + 130,
        193,
        ["No gates", "Activity at both queries"][j],
        10,
        ink,
        font="B",
    )
    for n in range(0, 25, 4):
        label(x(n), 21, str(n), 8)
    for h in range(5):
        line(x(0), y(h / 4), x(24), y(h / 4))
        label(x(0) - 4, y(h / 4) - 3, f"{h / 4:.0%}", 8, align="right")
    line(x(16), y(0), x(16), y(1), grey, 0.85)
    for k, (m, col) in enumerate(zip([72, 76, 80], [grey, red, teal], strict=True)):
        d = next(r for r in dist if r["m"] == str(m) and r["gate"] == gate)
        counts = [int(d[f"n{i}"]) for i in range(25)]
        pts = [(x(n), y(sum(counts[n:]) / sum(counts))) for n in range(25)]
        for a, b in itertools.pairwise(pts):
            line(*a, *b, col, 1.5)
        for pt in pts:
            dot(*pt, col, 1.55)
        if not j:
            line(103 + 97 * k, 5, 120 + 97 * k, 5, col, 1.7)
            label(128 + 97 * k, 2, f"m = {m}", 8.5, col, "left", "B")
c.showPage()
with open("data/sixteen-windows/control.csv") as f:
    tab = [d for d in csv.DictReader(f) if d["type"] == "1"]
label(
    0, 220, "Type 1 at 16 or more windows, with activity required", 11, ink, "left", "B"
)
for i, pop in enumerate(["all", "high"]):
    col = [teal, red][i]
    offset = 148 + 174 * i
    label(
        offset + 82, 194, ["All retained starts", "High starts"][i], 10, col, font="B"
    )
    rows = [r for r in tab if r["part"] == pop]
    vals = [float(r["expected"]) for r in rows] + [int(rows[0]["actual"])]
    scale = 122 / [700, 450][i]
    for j, z in enumerate(vals):
        yy = 167 - 32 * j
        if i == 0:
            label(
                1,
                yy - 3,
                [
                    "Activity only",
                    "Add prefix",
                    "Add entrance weight",
                    "Add first bit",
                    "Observed",
                ][j],
                9,
                ink,
                "left",
                "B" if j == 4 else "R",
            )
        line(offset, yy, offset + 122, yy)
        line(offset, yy, offset + z * scale, yy, col, 3 if j == 4 else 1.5)
        dot(offset + z * scale, yy, col, 3.5 if j == 4 else 2.6)
        label(
            offset + 166,
            yy - 3,
            str(z) if j == 4 else f"{z:.2f}",
            9,
            col,
            "right",
            "B" if j == 4 else "R",
        )
label(
    1,
    6,
    "The two panels use different scales. Values are expected or observed numbers of starts.",
    8.5,
    grey,
    "left",
)
c.showPage()
c.save()
