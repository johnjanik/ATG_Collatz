"""Five vector figures for recurrence across resolutions."""
import csv
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from resolution_profiles import BETA, mass

ROOT = Path(__file__).resolve().parents[1]
for face in ("Vera", "VeraBd"):
    name = Path(reportlab.__file__).parent/"fonts"/(face+".ttf")
    pdfmetrics.registerFont(TTFont(face, str(name)))
ink, slate, teal, shade, rule, orange, white = map(
    HexColor, ("#173249", "#445D75", "#006C65", "#DBEFEA", "#CBDAE5", "#B7481C", "#FFFFFF")
)
c = Canvas(str(ROOT/"build/resolutions-figures.pdf"), pagesize=(476, 170), invariant=True)
c.setTitle("Common witnesses across Collatz resolutions")


def label(x, y, txt, size=9, color=ink, bold=False, align="center"):
    c.setFillColor(color)
    c.setFont("VeraBd" if bold else "Vera", size)
    {"center": c.drawCentredString, "left": c.drawString,
     "right": c.drawRightString}[align](x, y, str(txt))


def line(x, y, u, v, color=rule, width=.65):
    c.setLineWidth(width)
    c.setStrokeColor(color)
    c.line(x, y, u, v)


def dot(x, y, color, r=2.25):
    c.setFillColor(color)
    c.circle(x, y, r, fill=1, stroke=0)


def key(x, y, text, color):
    line(x, y, x+16, y, color, 2)
    label(x+22, y-3, text, 8.5, color, True, "left")


def trace(points, color, mark=False):
    prev = None
    for pt in points:
        if prev:
            line(*prev, *pt, color, 1.6)
        if mark:
            dot(*pt, color)
        prev = pt


def read(name):
    with (ROOT/"data"/name).open() as stream:
        return [{k: int(v) for k, v in row.items()} for row in csv.DictReader(stream)]


def axes(ymax, ticks, bottom, top, left=38, right=464, percent=False):
    def pos(t):
        return bottom+(top-bottom)*t/ymax
    for y in ticks:
        line(left, pos(y), right, pos(y))
        label(left-7, pos(y)-3, f"{y:.0%}" if percent else f"{y:g}",
              8, slate, align="right")
    return pos


# Consecutive intervals, drawn on a relative horizontal scale. The marked
# column meets exponents 13, 14, 15, 17. It can choose 13 and 17 locally.
key(41, 160, "Selected once", teal)
key(187, 160, "Other intervals", slate)
key(351, 160, "One resolution", orange)
for i, j in enumerate((10, 11, 13, 14, 15, 17, 18, 19, 21)):
    y = 140-14*i
    active = j in (10, 14, 18)
    label(27, y-3, j, 9, teal if active else slate, active)
    line(42+35*i, y, 42+35*(i+4), y, teal if active else slate, 5 if active else 2.1)
line(42+35*5.5, 21, 42+35*5.5, 146, orange, 1.5)
label(27, 4, "j", 9, slate, True)
label(251, 4, "Increasing resolution", 9, slate)
c.showPage()

# Lifetimes at the two ends of the speed interval, in terms of A / m.
c.setPageSize((476, 151))
key(123, 142, "Tolerance 1", ink)
key(262, 142, "Tolerance 0.35", teal)
for i, center in enumerate((20, 40)):
    delta = (i+1)*1.5
    x0 = 37+241*i
    y = axes(1, (0, .25, .5, .75, 1), 34, 123, x0, x0+189, True)
    for eta, color in ((1, ink), (.35, teal)):
        points = []
        for j in range(301):
            a = center+delta*(j/150-1)
            share = max(0, min(20+eta, a)-max(20-eta, a/2))/(2*eta)
            points.append((x0+189*j/300, y(share)))
        trace(points, color)
    dot(x0+94.5, y(.5), orange, 3.1)
    for j in range(-1, 2):
        label(x0+94.5+63*j, 21, center+(i+1)*j, 8, slate)
    label(x0+94.5, 4, ("Lower" if not i else "Upper")+" endpoint of A / m", 8.5, ink)
c.showPage()

c.setPageSize((476, 154))
key(74, 145, "Single start", orange)
key(234, 145, "Minimum over progressions", teal)
y = axes(.44, (0, .1, .2, .3, .4), 30, 130, percent=True)
for bias, color in ((0, orange), (BETA, teal)):
    trace([(38+426*j/400, y(mass(1, j/10-20, bias))) for j in range(401)], color)
    dot(251, y(mass(1, 0, bias)), color)
for j in range(-20, 21, 5):
    label(251+j*10.65, 18, j, 8, slate)
label(251, 3, "Time displacement in units of the square root of log height", 8.6, slate)
c.showPage()

c.setPageSize((476, 154))
key(45, 145, "Word sum", slate)
key(185, 145, "Cut sum", orange)
key(314, 145, "Actual union", teal)
y = axes(.56, (0, .1, .2, .3, .4, .5), 29, 132, percent=True)
data = read("resolution_cuts.csv")
for field, color in (("word_sum", slate), ("cut_sum", orange), ("any_cut", teal)):
    trace([(38+(d["length"]-2)*426/16, y(d[field]/d["modulus"])) for d in data],
          color, True)
for j in range(2, 19):
    label(38+(j-2)*426/16, 17, j, 8, slate)
label(251, 2, "Length H", 8.5, slate)
c.showPage()

c.setPageSize((476, 158))
key(70, 149, "Latest visit E", teal)
key(244, 149, "Scale bound 19(m - 1)", orange)
y = axes(535, (0, 100, 200, 300, 400, 500), 30, 135)
x = lambda m: 38+426*(m-5)/23
data = read("resolution_scan.csv")
trace([(x(5), y(19*4)), (x(28), y(19*27))], orange)
trace([(x(d["bits"]), y(d["last_time"])) for d in data], teal, True)
for j in range(5, 29):
    label(x(j), 18, j, 7.4, slate)
label(251, 3, "Target shell m", 8.5, slate)
c.showPage()
c.save()
