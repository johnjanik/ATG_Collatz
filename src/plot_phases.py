"""Phase transport, exact digit-chain counts and the finite target families."""
import csv
from math import log2, log10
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
c = Canvas(str(ROOT/"build/phases-figures.pdf"), pagesize=(476, 128), invariant=True)
c.setTitle("Targets near powers of three")


def label(x, y, text, size=9, color=ink, bold=False, align="center"):
    c.setFillColor(color)
    c.setFont("VeraBd" if bold else "Vera", size)
    {"center": c.drawCentredString, "left": c.drawString,
     "right": c.drawRightString}[align](x, y, str(text))


def line(x, y, u, v, color=rule, width=.65):
    c.setLineWidth(width)
    c.setStrokeColor(color)
    c.line(x, y, u, v)


def mark(x, y, color, square=False):
    c.setFillColor(color)
    if square:
        c.rect(x-2.15, y-2.15, 4.3, 4.3, fill=1, stroke=0)
    else:
        c.circle(x, y, 2.4, fill=1, stroke=0)


def read(name):
    with (ROOT/"data"/name).open() as source:
        return [{key: int(v) for key, v in row.items()} for row in csv.DictReader(source)]


# At E=5 the start 16(2^44-1)/3 reaches 2^43. All the next 20 steps
# are even, so the transported sum modulo one is constant exactly.
a = log2(3)
mark(33, 120, teal)
label(41, 117, "Target phase", color=teal, bold=True, align="left")
mark(169, 120, orange, True)
label(177, 117, "Arrival phase", color=orange, bold=True, align="left")
line(310, 120, 328, 120, ink, 1.5)
label(333, 117, "Sum modulo one", bold=True, align="left")
for j in range(5):
    y = 22+20*j
    line(33, y, 464, y)
    label(25, y-3, f"{j/4:g}", 8, slate, align="right")
line(33, 22+80*((48/a) % 1), 464, 22+80*((48/a) % 1), ink, 1.2)
for h in range(21):
    x = 33+21.55*h
    mark(x, 22+80*(((43-h)/a) % 1), teal)
    mark(x, 22+80*(((5+h)/a) % 1), orange, True)
    if h % 2 == 0:
        label(x, 10, h, 8, slate)
label(248, .4, "Additional shortcuts h", 8, slate)
c.showPage()

# Use a linear scale for the first four digits and a logarithmic scale
# for the positive tail. Never round a small nonzero fraction to zero.
c.setPageSize((476, 186))
rows = read("phase_lifts.csv")
for j in range(6):
    y = 30+21.6*j
    line(36, y, 210, y)
    label(29, y-3, f"{j*10}%", 8, slate, align="right")
for j in (0, 3, 6, 9, 12):
    y = 138-108*j/13
    line(283, y, 467, y)
    label(276, y-3, "1" if not j else f"1e-{j}", 8, slate, align="right")
for j in range(1, 5):
    label(36+58*(j-1), 18, j, 8, slate)
for j in range(1, 14, 2):
    label(283+184*(j-1)/12, 18, j, 8, slate)
label(123, 148, "Share of all inputs", 9, ink, True)
label(375, 148, "Positive shares on a log scale", 9, ink, True)
for center in (123, 375):
    label(center, 3, "Extra ternary digits L", 8.5, slate)
for x, t, color in [(42, 4, slate), (151, 10, orange), (260, 16, ink), (369, 22, teal)]:
    line(x, 174, x+19, 174, color, 1.5)
    mark(x+9.5, 174, color, t in (10, 22))
    label(x+26, 171, f"t = {t}", color=color, bold=True, align="left")
    last = [None, None]
    for r in rows:
        if r["steps"] != t:
            continue
        j = r["extra_trits"]-1
        p = r["synchronized"]/r["total"]
        points = [None, None]
        if j < 4:
            points[0] = (36+58*j, 30+216*p)
        if p:
            points[1] = (283+184*j/12, 138+108*log10(p)/13)
        for side, pt in enumerate(points):
            if pt is None:
                continue
            if last[side]:
                line(*last[side], *pt, color, 1.35)
            mark(*pt, color, t in (10, 22))
            last[side] = pt
c.showPage()

c.setPageSize((476, 219))
rows = read("phase_targets.csv")
keys = sorted({(r["ell"], r["offset"]) for r in rows})
xs = [33, 105, 183, 263, 349, 435]
label(7, 203, "Targets on one orbit", 10, ink, True, "left")
label(226, 203, "Inverse odd steps per offset", 10, teal, True, "left")
for x, text in zip(xs, ["Index i", "Power j", "Excess"]):
    label(x, 174, text, 9, slate, True)
label(xs[2], 160, "ppm", 8.5, slate)
for x, (ell, e) in zip(xs[3:], keys):
    label(x, 174, f"e = {e:,}", 9, teal, True)
    label(x, 160, f"ell = {ell:,}", 8.5, slate)
line(1, 151, 475, 151, slate, 1)
levels = [HexColor(v) for v in ("#E9F6F3", "#CDE9E3", "#9DD4CA", "#4A9E93", "#006C65")]
for ix, i in enumerate(sorted({r["i"] for r in rows})):
    group = {r["ell"]: r for r in rows if r["i"] == i}
    y = 135-29*ix
    first = group[keys[0][0]]
    for x, key in zip(xs, ("i", "j", "target_ppm")):
        label(x, y-3.5, f"{first[key]:,}", 10)
    for x, (ell, e) in zip(xs[3:], keys):
        d = group[ell]["inverse_odd"]
        level = min(4, (d-150)//70)
        c.setFillColor(levels[level])
        c.roundRect(x-40, y-13, 80, 26, 2, fill=1, stroke=0)
        label(x, y-3.5, d, 11, white if level == 4 else ink, True)
    line(1, y-14.5, 218, y-14.5)
c.showPage()
c.save()
