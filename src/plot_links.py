"""Cumulative mass of the most occupied residues in a genuine high-digit cell."""

from itertools import accumulate
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from link_counts import rows

pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))
root = Path(__file__).resolve().parents[1]
pdf = Canvas(str(root / "build/link-plot.pdf"), pagesize=(470, 215), invariant=True)
pdf.setTitle("Concentration of a projected shift and its translates")
ink, slate, sea, rust, grid = [
    HexColor(x) for x in ("#173249", "#435D71", "#006C65", "#BF5920", "#CFDED9")
]


def label(x, y, s, color=slate, align="center", bold=False):
    pdf.setFillColor(color)
    pdf.setFont("VeraBold" if bold else "Vera", 9)
    {
        "center": pdf.drawCentredString,
        "left": pdf.drawString,
        "right": pdf.drawRightString,
    }[align](x, y, s)


def line(x0, y0, x1, y1, color, width=0.6):
    pdf.setLineWidth(width)
    pdf.setStrokeColor(color)
    pdf.line(x0, y0, x1, y1)


hist = {}
list(rows(19, 12, 14, hist))
links, hits, single, full = hist[7, 2]
assert (len(links), len(hits), len(single), len(full)) == (19, 57, 321, 565)


def X(i):
    return 40 + 410 * i / 729


def Y(p):
    return 31 + 135 * p


label(40, 198, "Share of the mass in the busiest residues", ink, "left", True)
label(245, 1, "Number of residues included", ink, bold=True)
for i in [0, 100, 200, 300, 400, 500, 600, 729]:
    label(X(i), 15, str(i))
    line(X(i), 31, X(i), 166, grid)
for i in range(5):
    y = Y(i / 4)
    label(33, y - 3, f"{i * 25}%", align="right")
    line(40, y, 450, y, grid)
pdf.setDash([3, 2])
line(40, 31, 450, 166, slate, 1)
pdf.setDash([])
for h, c, x, s in [
    (hits, rust, 39, "Original hits"),
    (single, ink, 155, "Middle + shifts"),
    (full, sea, 291, "Hits + shifts"),
]:
    line(x, 182, x + 12, 182, c, 1.8)
    label(x + 17, 179, s, ink, "left")
    arr = sorted(h.values(), reverse=True)
    tot = sum(arr)
    path = pdf.beginPath()
    path.moveTo(40, 31)
    for i, q in enumerate(accumulate(arr), 1):
        path.lineTo(X(i), Y(q / tot))
    path.lineTo(450, 166)
    pdf.setStrokeColor(c)
    pdf.setLineWidth(1.65)
    pdf.drawPath(path)
line(399, 182, 413, 182, slate, 1)
label(416, 179, "Uniform", ink, "left")
pdf.save()
