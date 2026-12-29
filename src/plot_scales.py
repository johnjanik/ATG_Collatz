"""Coverage of scale intervals from direct and constructed Collatz paths."""

import csv
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parents[1]

fonts = Path(reportlab.__file__).resolve().parent / "fonts"
for face in ("Vera", "VeraBd"):
    pdfmetrics.registerFont(TTFont(face, str(fonts / (face + ".ttf"))))
ink, teal, orange, grid, pale, slate, shade = map(
    HexColor,
    ["#173249", "#006C65", "#BD461C", "#CDDAE3", "#EAF4F3", "#465C6C", "#FBE5D6"],
)
pdf = Canvas(
    str(ROOT / "build/scales-figures.pdf"), pagesize=(476, 259), invariant=True
)
pdf.setTitle("Exceptional scales and closed coverage")


def label(x, y, s, size=9, color=slate, align="left", bold=False):
    pdf.setFillColor(color)
    pdf.setFont("VeraBd" if bold else "Vera", size)
    out = {
        "left": pdf.drawString,
        "right": pdf.drawRightString,
        "center": pdf.drawCentredString,
    }
    out[align](x, y, str(s))


def line(x, y, u, v, color=grid, width=0.5):
    pdf.setLineWidth(width)
    pdf.setStrokeColor(color)
    pdf.line(x, y, u, v)


def rows(name):
    with (ROOT / "data" / (name + ".csv")).open() as source:
        return list(csv.DictReader(source))


def fill(x, y, w, h, color):
    pdf.setFillColor(color)
    pdf.rect(x, y, w, h, stroke=0, fill=1)


def horizontal(a, b, y, h, color):
    if b > a:
        fill(a, y-h/2, b-a, h, color)


table = rows("scale_lengths")
label(2, 244, "Share of the scale interval", 12, ink, bold=True)
label(2, 228, "H from 16 to 32 billion", 9)
fill(228, 228, 11, 9, teal)
label(244, 229, "Exceptional", 8.5, ink)
fill(309, 228, 11, 9, HexColor("#ADC9D0"))
label(325, 229, "Other crossings", 8.5, ink)
for i, den in enumerate((50, 100)):
    left = 44+218*i
    label(left, 204, f"Tolerance 1/{den}", 10.5, ink, bold=True)
    for j in (0, 1, 2):
        x = left+81*j
        label(x, 8, f"{50*j}%", 8.3, slate, "center")
        line(x, 20, x, 192)
    for j, t in enumerate(u for u in table if u["tolerance_den"] == str(den)):
        y = 184-19.3*j
        if not i:
            label(32, y-3.2, t["M"], 8.3, ink, "right")
        width = 162
        scale = int(t["Y"])*(1 << 64)
        all_cross = int(t["crossing_units"])/scale
        bad = int(t["bad_lower"])/scale
        horizontal(left, left+width, y, 11, HexColor("#F0F4F6"))
        horizontal(left, left+width*all_cross, y, 11, HexColor("#ADC9D0"))
        horizontal(left, left+width*bad, y, 11, teal)
        label(left+width+4, y-3, f"{bad*100:.1f}%", 8.2, teal if bad else slate, bold=True)
label(32, 204, "M", 9, ink, "right", True)
pdf.showPage()

label(2, 244, "Eight starts cover a whole interval", 12, ink, bold=True)
label(2, 227, "First depth 2,100    /    Four consecutive depths    /    Tolerance 0.002", 9)
left, width = 60, 408
for j in range(6):
    a = left+width*j/5
    line(a, 44, a, 200)
    label(a, 31, f"{1+j/5:.1f}", 8.6, slate, "center")
label(47, 205, "Stream", 8.4, ink, "right", True)
label(left, 205, "Intervals certified by the seven suffixes", 9, ink, bold=True)
line(left, 44, left+width, 44)
last_end = None
for j, row in enumerate(rows("scale_cover")):
    y = 189-19*j
    x = int(row["x_hex"], 16)
    base = 150 << 3133
    a = left+width*max(0, (101*x-base)/base)
    b = left+width*min(1, (112*x-base)/base)
    label(47, y-3, row["stream"], 9, ink, "right")
    line(left, y, left+width, y, HexColor("#E3EBEF"))
    if last_end is not None:
        horizontal(a, last_end, y+9.5, 19, HexColor("#FAD7B7"))
    horizontal(a, b, y, 9, teal)
    line(a, y-5, a, y+5, ink, 1)
    line(b, y-5, b, y+5, ink, 1)
    last_end = b
label(253, 7, "Scale H divided by the lower endpoint of the band", 9.4, ink, "center")
pdf.showPage()
pdf.save()
