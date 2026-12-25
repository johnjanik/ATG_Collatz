"""Growth of the ninth moment as further ternary bin digits are revealed."""

from math import log2
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from check_increments import read

pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))
root = Path(__file__).resolve().parents[1]
pdf = Canvas(
    str(root / "build/completion-plot.pdf"), pagesize=(470, 174), invariant=True
)
pdf.setTitle("Ninth moment of conditional means")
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


profile = [
    (r, log2(n * 3 ** (8 * r) / M**9))
    for m, k, h, j, r, M, _, _, n, *_ in read("completion_cells")
    if (m, k, h) == (19, 12, 10)
]
assert len(profile) == 7
X = [35 + 66 * i for i in range(7)]
pdf.setFillColor(HexColor("#EAF5F3"))
pdf.rect(35, 32, 132, 112, stroke=0, fill=1)
for i in range(4):
    y = 32 + 34 * i
    line(35, y, 438, y, grid)
    label(25, y - 3, str(2 * i), align="right")
label(35, 158, "Log excess over the uniform ninth moment (bits)", ink, "left", True)
label(101, 122, "3r ≤ j", sea, bold=True)
label(235, 1, "Number of low ternary digits revealed", ink, bold=True)
for i, v in profile:
    y = 32 + 17 * v
    label(X[i], 15, str(i))
    if i:
        line(
            X[i - 1], 32 + 17 * profile[i - 1][1], X[i], y, sea if i <= 2 else rust, 1.7
        )
    pdf.setFillColor(sea if i <= 2 else rust)
    pdf.circle(X[i], y, 2.9, fill=1, stroke=0)
    if i in (2, 6):
        label(X[i] - 8, y + 7, f"{v:.3f}", ink, "right", True)
pdf.save()
