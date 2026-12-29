"""Moving target grids, finite survivor counts and the phase restriction."""
import csv
from math import cos, log10, log2, pi, sin
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parents[1]
for face in ("Vera", "VeraBd"):
    pdfmetrics.registerFont(TTFont(face, str(Path(reportlab.__file__).parent/"fonts"/(face+".ttf"))))
ink, slate, teal, fill, rule, orange, white = map(
    HexColor, ("#173249", "#445D75", "#006C65", "#DBEFEA", "#CBDAE5", "#B7481C", "#FFFFFF")
)
c = Canvas(str(ROOT/"build/returns-figures.pdf"), pagesize=(476, 164), invariant=True)
c.setTitle("Positive returns and common targets")


def label(x, y, text, size=10, color=ink, bold=False, align="center"):
    c.setFillColor(color)
    c.setFont("VeraBd" if bold else "Vera", size)
    {"center": c.drawCentredString, "left": c.drawString,
     "right": c.drawRightString}[align](x, y, str(text))


def line(x, y, u, v, color=rule, width=1):
    c.setLineWidth(width)
    c.setStrokeColor(color)
    c.line(x, y, u, v)


def x_at(a):
    return 42+(a-18)*13


def y_at(k):
    return 24+(k-7)*3.5


path = c.beginPath()
path.moveTo(x_at(18), y_at(9))
for a, k in ((42, 21), (42, 42), (18, 18)):
    path.lineTo(x_at(a), y_at(k))
path.close()
c.setFillColor(fill)
c.drawPath(path, fill=1, stroke=0)
for a in (20, 25, 30, 35, 40):
    line(x_at(a), y_at(7), x_at(a), y_at(42), rule, .6)
    label(x_at(a), 11, a, 9, slate)
for k in (10, 20, 30, 40):
    line(x_at(18), y_at(k), x_at(42), y_at(k), rule, .6)
    label(31, y_at(k)-3, k, 9, slate, align="right")
line(x_at(18), y_at(7), x_at(42), y_at(7), slate, .8)
line(x_at(18), y_at(7), x_at(18), y_at(42), slate, .8)
for f in (1, .5):
    line(x_at(18), y_at(f*18), x_at(42), y_at(f*42), teal, 1.45)
line(x_at(18), y_at(20), x_at(42), y_at(20), orange, 1.6)
for a in (20, 40):
    c.setFillColor(white)
    c.setStrokeColor(orange)
    c.setLineWidth(1.9)
    c.circle(x_at(a), y_at(20), 3.5, fill=1)
label(38, 153, "Grid ratio  k/m", 10, ink, True, "left")
label(367, 11, "Time ratio  A/m", 10, ink, True, "left")
label(366, y_at(42)-3, "k = A", 10, teal, True, "left")
label(366, y_at(21)+4, "k = A/2", 10, teal, True, "left")
label(366, y_at(20)-9, "k = 20m", 10, orange, True, "left")
label(x_at(33), y_at(25), "Allowed grids", 10, teal, True)
c.showPage()

with (ROOT/"data/return_sieve.csv").open() as handle:
    rows = list(csv.DictReader(handle))
c.setPageSize((476, 178))
label(1, 164, "After the filters", 10, ink, True, "left")
label(474, 164, "Starts remaining", 10, ink, True, "right")
for power in range(0, 11, 2):
    x = 111+21*power
    line(x, 26, x, 151, rule, .8)
    label(x, 11, ("1", "100", "10k", "1M", "100M", "10B")[power//2], 9, slate)
for row, (name, col) in enumerate(zip(
        ("Before jumps", "4 jumps", "12 jumps", "32 jumps", "50 jumps"),
        ("tested", "after_4", "after_12", "after_32", None))):
    y = 140-row*26
    count = sum(int(r[col]) for r in rows) if col else sum(
        int(r["tested"]) for r in rows if int(r["max_jumps"]) > 50)
    label(1, y-3, name, 10, slate, align="left")
    if count:
        c.setFillColor(teal)
        c.roundRect(111, y-5, 21*log10(count), 10, 2, stroke=0, fill=1)
    else:
        label(122, y-3, "No survivors", 10, orange, True, "left")
    label(474, y-3, f"{count:,}", 10, ink, True, "right")
c.showPage()
# Arc test for integers E in [240,280]. This is only the geometric filter.
c.setPageSize((476, 83))
alpha = log2(3)
cx, cy, radius = 39, 41.5, 32
c.setStrokeColor(rule)
c.setLineWidth(1)
c.circle(cx, cy, radius, stroke=1)
c.setStrokeColor(teal)
c.setLineWidth(5.0)
c.arc(cx-radius, cy-radius, cx+radius, cy+radius, 0, 360*.412/alpha)
line(109, 36, 463, 36, rule, .8)
label(106, 64, "Division count E", 10, ink, True, "left")
label(469, 64, "11 of 41 pass the arc test", 9.5, teal, True, "right")
for E in range(240, 281):
    phase = (E-3) % alpha
    x = 109+(E-240)*8.85
    good = phase <= .412
    color = teal if good else slate
    angle = 2*pi*phase/alpha
    c.setFillColor(white if good else slate)
    c.circle(cx+radius*cos(angle), cy+radius*sin(angle), 1.2 if good else 1.35,
             stroke=0, fill=1)
    line(x, 36, x, 48 if good else 31, color if good else rule, 1.1)
    c.setFillColor(color)
    c.circle(x, 48 if good else 31, 2.5 if good else 1.45, stroke=0, fill=1)
    if good:
        label(x, 12, E, 8, teal, True)
label(cx, cy+2, "E − 3", 8.3, ink, True)
label(cx, cy-9, "mod log 3", 7.8, ink)
c.showPage()
c.save()
