"""Vector figures for the affine circle map and the optimal agreement fraction."""

from math import comb, cos, pi, sin
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

base = Path(__file__).resolve().parents[1]
for face in ("Vera", "VeraBd"):
    pdfmetrics.registerFont(TTFont(face, str(Path(reportlab.__file__).parent/"fonts"/(face+".ttf"))))
ink, slate, teal, light, rule, orange, white = map(
    HexColor, ("#173249", "#445D75", "#006C65", "#ACCBCE", "#CBDAE5", "#B7481C", "#FFFFFF")
)
c = Canvas(str(base/"build/solenoid-figures.pdf"), pagesize=(476, 195), invariant=True)
c.setTitle("Two finite circles and one continuous map")


def label(x, y, value, size=10, color=ink, bold=False, align="center"):
    c.setFillColor(color)
    c.setFont("VeraBd" if bold else "Vera", size)
    {"center": c.drawCentredString, "left": c.drawString,
     "right": c.drawRightString}[align](x, y, str(value))


def line(x, y, u, v, color=rule, width=1):
    c.setLineWidth(width)
    c.setStrokeColor(color)
    c.line(x, y, u, v)


def dot(x, y, radius, color):
    c.setFillColor(color)
    c.circle(x, y, radius, stroke=0, fill=1)


for x, n, mark in ((89, 8, 3), (387, 9, 4)):
    y, radius = 101, 6.9*n

    def xy(t, r=radius):
        return x+r*sin(2*pi*t/n), y+r*cos(2*pi*t/n)

    c.setLineWidth(1.4)
    c.setStrokeColor(slate)
    c.circle(x, y, radius, stroke=1, fill=0)
    label(x, y+4, "INPUT" if n == 8 else "OUTPUT", 9, slate, True)
    label(x, y-12, f"Period {n}", 12, ink, True)
    for j in range(n):
        line(*xy(j, radius-6), *xy(j, radius+5), ink, 1.2)
        u, v = xy(j, radius+16)
        label(u, v-3.5, j, 10.2, teal if j == mark else ink, j == mark)
        if n == 8 and j != mark:
            dot(*xy(j), 3, orange)
    if n == 9:
        for j in range(8):
            if j != 3:
                dot(*xy((9*j+5)/8), 3, orange)
    dot(*xy(mark), 6.5, white)
    dot(*xy(mark), 5, teal)
line(183, 101, 293, 101, teal, 1.5)
line(285, 105, 293, 101, teal, 1.5)
line(285, 97, 293, 101, teal, 1.5)
label(238, 114, "(9t + 5) / 8", 13, ink, True)
label(238, 78, "3 maps to 4", 10, teal, True)
label(238, 63, "19 maps to 22", 9, slate)
c.showPage()

label(0, 180, "How many 12-bit inputs share one real slope?", 12, ink, True, "left")
label(0, 162, "Each column counts parity words with the indicated number of odd steps.",
      9, slate, False, "left")
y0 = 41
for i, val in enumerate((0, 250, 500, 750, 1000)):
    y = y0+val*0.108
    line(30, y, 475, y, rule, 0.6)
    label(24, y-3, val, 8.4, slate, align="right")
for j in range(13):
    x, count = 49+34*j, comb(12, j)
    c.setFillColor(teal if j == 6 else light)
    c.rect(x-11, y0, 22, 0.108*count, stroke=0, fill=1)
    label(x, y0+0.108*count+4, count, 8.5, teal if j == 6 else ink, j == 6)
    label(x, 26, j, 9, ink)
label(252, 6, "Odd steps among 12 shortcuts", 9.2, slate)
c.showPage()
c.save()
