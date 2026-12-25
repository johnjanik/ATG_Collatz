"""Compare the two certified improvements over the mass bound."""

from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from bin_orders import TARGETS

root = Path(__file__).resolve().parents[1]
pdf = Canvas(str(root / "build/bin-plot.pdf"), pagesize=(465, 220), invariant=True)
pdf.setTitle("Extra exponent in the population bound for heavy bins")
pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))
ink, slate, teal, rust, grid = [
    HexColor(v) for v in ("#173249", "#435D71", "#006C65", "#B84815", "#CFDED9")
]


def label(x, y, val, colour=ink, bold=False, size=9, align="left"):
    pdf.setFillColor(colour)
    pdf.setFont("VeraBold" if bold else "Vera", size)
    {
        "left": pdf.drawString,
        "right": pdf.drawRightString,
        "center": pdf.drawCentredString,
    }[align](x, y, str(val))


def bound(flag, x):
    return max(
        0,
        max(
            pct / 100 * (x - float(t))
            for (f, pct, _), t in TARGETS.items()
            if f == flag
        ),
    )


def chart(left, lo, hi, top, step, title):
    x = lambda u: left + 172 * (u - lo) / (hi - lo)
    y = lambda t: 38 + 123 * t / top
    label(left, 171, title, ink, True)
    for j in range(5):
        t = j * top / 4
        pdf.setLineWidth(0.55)
        pdf.setStrokeColor(slate if not j else grid)
        pdf.line(left, y(t), left + 172, y(t))
        label(left - 5, y(t) - 3, (f"{t:g}"), slate, size=8, align="right")
    for j in range(round((hi - lo) / step) + 1):
        u = lo + j * step
        label(x(u), 24, (f"{u:.2f}"), slate, size=8, align="center")
    label(left + 86, 6, "Level s / J", slate, align="center")
    for flag, colour in [(1, teal), (0, rust)]:
        pdf.setStrokeColor(colour)
        pdf.setLineWidth(2)
        path = pdf.beginPath()
        for i in range(501):
            u = lo + (hi - lo) * i / 500
            val = bound(flag, u)
            if i == 0 or val <= 0:
                path.moveTo(x(u), y(val))
            else:
                path.lineTo(x(u), y(val))
        pdf.drawPath(path)


label(1, 202, "Lower bound on (b - s) / J", ink, True, 11)
for i, (text, colour) in enumerate([("All weights", rust), ("Minimum weight", teal)]):
    x0 = 229 + i * 104
    pdf.setStrokeColor(colour)
    pdf.setLineWidth(2)
    pdf.line(x0, 205, x0 + 15, 205)
    label(x0 + 20, 202, text, colour, True, 8.5)
chart(35, 0.1, 0.9, 0.6, 0.2, "Population bounds")
chart(273, 0.2, 0.4, 0.08, 0.05, "Detail near the first gain")
pdf.save()
