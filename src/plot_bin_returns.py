"""Finite word deletions and the gain from grouping shifts at variable width."""

import csv
from math import log2
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

root = Path(__file__).resolve().parents[1]
pdf = Canvas(
    str(root / "build" / "return-plots.pdf"), pagesize=(475, 270), invariant=True
)
pdf.setTitle("Bin recurrence and the shift grouping estimate")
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


with (root / "data" / "bin_returns.csv").open() as inp:
    data = [
        {k: int(x) for k, x in r.items()}
        for r in csv.DictReader(inp)
        if int(r["cap"]) == 11 and int(r["bin_bits"]) == 4
    ]
for x, c, name in [
    (4, slate, "Up to 11 words"),
    (126, sea, "More on first pass"),
    (258, light, "Later passes"),
    (372, grid, "Still present"),
]:
    rect(x, 250, 11, 10, c)
    label(x + 15, 251, name, bold=True)
label(4, 222, "m / h", bold=True)
label(468, 222, "Removed", bold=True, right=True)
for j, r in enumerate(data):
    y = 195 - 25 * j
    label(4, y + 3, f"{r['m']} / {r['depth']}", bold=True)
    for c, name in [
        (grid, "nines"),
        (light, "masks_removed"),
        (sea, "masks_first"),
        (slate, "cap_only"),
    ]:
        rect(49, y, 318 * r[name] / r["nines"], 14, c)
    label(470, y + 3, f"{r['masks_removed']:,} / {r['nines']:,}", right=True)
for j in range(5):
    label(49 + j * 318 / 4, 19, f"{25 * j}%", center=True)
pdf.showPage()


def entropy(v):
    return -v * log2(v) - (1 - v) * log2(1 - v)


alpha = log2(3)
p = 1 / alpha
d = entropy(p)
b = 0.615719
cost = -p * log2(b) - (1 - p) * log2(1 - b) - 1 + 0.000002772 / 4


def gain(sigma):
    beta = alpha * sigma / 3

    def variable(B):
        return B * (95 * cost + entropy(p - (sigma - p) / B))

    return 1500 * 14 / 78 * (variable(1 / 3) - variable(beta))


def xscale(t):
    return 36 + 410 * (t - p) / (0.636 - p)


def yscale(t):
    return 41 + 61 * t


label(5, 251, "Reduction in the price coefficient, in thousandths", bold=True, size=10)
for j in range(7):
    y = yscale(j / 2)
    stroke(36, y, 446, y)
    label(29, y - 3, f"{j / 2:.1f}", right=True)
for t in [p, 0.632, 0.633, 0.634, 0.635, 0.636]:
    x = xscale(t)
    stroke(x, 41, x, 224)
    label(x, 24, "p" if t == p else f"{t:.3f}", center=True)
label(241, 4, "First weight divided by length", bold=True, center=True)
for j in range(100):
    u = p + (0.636 - p) * j / 100
    v = p + (0.636 - p) * (j + 1) / 100
    stroke(xscale(u), yscale(gain(u)), xscale(v), yscale(gain(v)), sea, 2.3)
pdf.setFillColor(sea)
pdf.circle(446, yscale(gain(0.636)), 3.1, stroke=0, fill=1)
label(439, yscale(gain(0.636)) + 6, f"{gain(0.636):.4f}", sea, True, right=True)
pdf.save()
