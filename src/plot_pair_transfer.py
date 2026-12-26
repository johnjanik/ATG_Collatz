"""Rates for the population bound and finite removal counts."""

import csv
from math import log2
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

root = Path(__file__).resolve().parents[1]
pdf = Canvas(
    str(root / "build" / "transfer-plots.pdf"), pagesize=(475, 270), invariant=True
)
pdf.setTitle("Population bounds and repeated removal by pair counts")
pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))
ink, sea, rust, sky, grid, slate, light = map(
    HexColor,
    ("#173249", "#006C65", "#B74817", "#48699A", "#D6E2EA", "#657588", "#A7D9D2"),
)


def label(x, y, s, colour=ink, bold=False, center=False, size=9, right=False):
    pdf.setFillColor(colour)
    pdf.setFont("VeraBold" if bold else "Vera", size)
    write = (
        pdf.drawCentredString
        if center
        else pdf.drawRightString
        if right
        else pdf.drawString
    )
    write(x, y, s)


def stroke(x1, y1, x2, y2, c=grid, w=0.5):
    pdf.setStrokeColor(c)
    pdf.setLineWidth(w)
    pdf.line(x1, y1, x2, y2)


def rect(x, y, w, h, c):
    pdf.setFillColor(c)
    pdf.rect(x, y, w, h, fill=1, stroke=0)


p = 1 / log2(3)
d = -p * log2(p) - (1 - p) * log2(1 - p)
theta = 1 - d
gamma = theta / d


def x1(t):
    return 40 + 417 * (t - 1000) / 300


def y1(z):
    return 38 + z * 0.309


for z in range(0, 601, 100):
    label(33, y1(z) - 3, str(z), right=True)
    stroke(40, y1(z), 457, y1(z))
for t in range(1000, 1301, 50):
    label(x1(t), 22, str(t), center=True)
    stroke(x1(t), y1(0), x1(t), y1(600))
for x, name, c, f in [
    (13, "Required", rust, lambda t: 2 * (t - 1000)),
    (
        111,
        "Load test",
        sky,
        lambda t: (
            (8 * gamma * (7 * (1000 - 7 * 126.4) - 150.22) + 56 * gamma * (t - 1000))
            / (1 + 56 * gamma)
        ),
    ),
    (220, "Unrestricted", sea, lambda t: theta / (1 + theta) * (2 * t - 651.79)),
    (358, "Earlier bound", slate, lambda t: theta * t),
]:
    stroke(x, 260, x + 15, 260, c, 2.6)
    label(x + 19, 257, name, c, True)
    stroke(x1(1000), y1(f(1000)), x1(1300), y1(f(1300)), c, 1.9)
    pdf.setFillColor(c)
    pdf.circle(x1(1276), y1(f(1276)), 3, stroke=0, fill=1)
label(39, 234, "Saving in bits per million steps", bold=True)
label(249, 4, "Excess in bits per million steps", bold=True, center=True)
pdf.showPage()
pdf.setPageSize((475, 245))
with (root / "data" / "pair_transfer.csv").open() as inp:
    rows = [
        {k: int(v) for k, v in r.items()}
        for r in csv.DictReader(inp)
        if int(r["cap"]) == 11
    ]
for x, c, name in [
    (75, sea, "First pass"),
    (196, light, "Later passes"),
    (326, grid, "Still present"),
]:
    rect(x, 228, 11, 10, c)
    label(x + 16, 229, name, bold=True)
label(8, 205, "m / h", bold=True)
label(460, 205, "Removed", bold=True, right=True)
for j, r in enumerate(rows):
    y = 181 - 25 * j
    label(6, y + 4, f"{r['m']} / {r['depth']}", bold=True)
    a = r["tree"] / r["nines"]
    b = r["total_removed"] / r["nines"]
    rect(54, y, 346, 15, grid)
    rect(54, y, 346 * b, 15, light)
    rect(54, y, 346 * a, 15, sea)
    label(460, y + 4, f"{b:.2%}", right=True)
for j in range(5):
    label(54 + j * 346 / 4, 12, f"{j * 25}%", center=True)
pdf.save()
