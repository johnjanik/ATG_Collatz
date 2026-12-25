"""Expected bit saving and certified lower bound for the 40-sample rule."""

from math import comb, log2
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from anchor_votes import RULES

pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))
root = Path(__file__).resolve().parents[1]
pdf = Canvas(str(root / "build/anchor-plot.pdf"), pagesize=(470, 226), invariant=True)
pdf.setTitle("Expected savings for rule 8")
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


def X(z):
    return 37 + 832 * (z - 0.4)


def Y(g):
    return 121 + 60 * g


n, b, B, c, v, g = RULES[7]
p = 1 / log2(3)


def H(z):
    return -z * log2(z) - (1 - z) * log2(1 - z)


gain = [
    1 - log2(1 + 2 ** float(max(-B, min(B, b * (n - 2 * i))))) for i in range(n + 1)
]


def curve(z):
    return sum(comb(n, i) * z**i * (1 - z) ** (n - i) * gain[i] for i in range(n + 1))


def lower(z):
    return float(g) + float(v) * (z - p) + float(c) * (H(z) - H(p))


for j in range(-3, 3):
    y = Y(j / 2)
    line(X(0.4), y, X(0.9), y, grid if j else slate)
    label(29, y - 3, f"{j / 2:.1f}", align="right")
for j in range(4, 10):
    x = X(j / 10)
    label(x, 17, f"{j / 10:.1f}")
    line(x, 31, x, 181, grid)
label(
    245, 2, "Fraction of partners predicting one on the actual branch", ink, bold=True
)
label(36, 210, "Saving per bit", ink, "left", True)
for x, color, s in [(164, sea, "Expected gain"), (313, rust, "Certified lower bound")]:
    pdf.setDash([4, 2] if color == rust else [])
    line(x, 213, x + 21, 213, color, 2)
    label(x + 28, 210, s, ink, "left")
pdf.setDash([2, 2])
line(X(p), 31, X(p), 182, slate)
pdf.setDash([])
label(X(p), 188, "p = 0.631")
for fun, color in [(curve, sea), (lower, rust)]:
    path = pdf.beginPath()
    for j in range(501):
        z = 0.4 + 0.001 * j
        (path.lineTo if j else path.moveTo)(X(z), Y(fun(z)))
    pdf.setStrokeColor(color)
    pdf.setLineWidth(2)
    pdf.setDash([4, 2] if color == rust else [])
    pdf.drawPath(path)
pdf.save()
