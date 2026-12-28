"""Two vector figures for the ghost-strip note. Uses the retained starts alone."""
import csv
from collections import Counter
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

from island import ROOT, path

fonts = Path(reportlab.__file__).resolve().parent / "fonts"
pdfmetrics.registerFont(TTFont("Vera", str(fonts/"Vera.ttf")))
pdfmetrics.registerFont(TTFont("Vera-Bold", str(fonts/"VeraBd.ttf")))
ink, teal, amber, slate, grid, wash = map(HexColor, [
    "#173249", "#006C65", "#C04A14", "#435D71", "#D5E1E5", "#F1F6F7"])
c = canvas.Canvas(str(ROOT/"build/island-figures.pdf"), pagesize=(476, 272), invariant=True)
c.setTitle("The 729 seam and the measured island")
with open(ROOT/"data/island_starts.csv") as f:
    starts = [int(row["n"]) for row in csv.DictReader(f)]
with open(ROOT/"data/island_scales.csv") as f:
    series = [list(map(int, row)) for row in list(csv.reader(f))[1:]]
points = Counter((e, o) for n in starts for e, o, x in path(n))
assert sum(v for (e, _), v in points.items() if e >= 729) == 3233


def label(x, y, text, color=slate, size=9, bold=False, center=False):
    c.setFillColor(color)
    c.setFont("Vera-Bold" if bold else "Vera", size)
    draw = c.drawCentredString if center else c.drawString
    draw(x, y, text)


def line(x, y, a, b, color=grid, width=.5):
    c.setLineWidth(width)
    c.setStrokeColor(color)
    c.line(x, y, a, b)


def plot_box(x, y, w, h, xlim, ylim, xs, ys, xname):
    def px(a):
        return x+w*(a-xlim[0])/(xlim[1]-xlim[0])

    def py(a):
        return y+h*(a-ylim[0])/(ylim[1]-ylim[0])

    c.setFillColor(wash)
    c.rect(x, y, w, h, fill=1, stroke=0)
    for tick in xs:
        line(px(tick), y, px(tick), y+h)
        label(px(tick), y-13, str(tick), size=8, center=True)
    for tick in ys:
        line(x, py(tick), x+w, py(tick))
        label(x-15, py(tick)-3, str(tick), size=8, center=True)
    label(x+w/2, y-31, xname, size=8.8, center=True)
    return px, py


for right in (False, True):
    left = 269 if right else 28
    label(left, 254, "B   Counting past 729" if right else "A   Modulo 729", ink, 11, True)
    label(left, 236, "Odd steps" if right else "Odd steps modulo 729", slate, 8.7)
    if right:
        px, py = plot_box(left, 55, 198, 171, (684, 770), (399, 467), [690, 710, 729, 750, 765],
                          [400, 420, 440, 460], "Even steps")
        for i in range(55, 225, 6):
            line(px(729), i, px(729), i+3, slate, .75)
    else:
        px, py = plot_box(left, 55, 198, 171, (-6, 735), (-10, 500), [0, 200, 400, 600, 729],
                          [0, 100, 200, 300, 400, 500], "Even steps modulo 729")
    for e, o in sorted(points):
        if right and (e < 685 or o < 400):
            continue
        c.setFillColor(teal if e < 729 else amber)
        a, b = px(e if right else e % 729), py(o)
        r = 1.02 if right else .40
        c.rect(a-r, b-r, 2*r, 2*r, stroke=0, fill=1)
    if not right:
        label(61, 201, "251 cells", amber, 9.4, True)
        line(43, 203, 57, 203, amber, .9)
    else:
        label(383, 78, "One continuous", ink, 8.5, True)
        label(383, 66, "band of paths", ink, 8.5, True)
for x, color, text in [(27, teal, "Before 729 divisions"), (269, amber, "After crossing the seam")]:
    c.setFillColor(color)
    c.rect(x, 3, 8, 8, stroke=0, fill=1)
    label(x+14, 3, text, color, 9, True)
c.showPage()

label(31, 251, "Occupied cells at each display resolution", ink, 12, True)
px, py = plot_box(32, 49, 425, 184, (728.5, 767.5), (-5, 270),
                  [729, 735, 740, 745, 750, 755, 760, 767], [0, 50, 100, 150, 200, 250],
                  "Display resolution k")
for k, _, _, _, count, *_ in series:
    c.setFillColor(amber if k in (729, 740, 750, 760) else teal)
    c.rect(px(k)-4, py(0), 8, py(count)-py(0), stroke=0, fill=1)
    if k in (729, 740, 750, 760):
        label(px(k), py(count)+4, str(count), amber, 8.5, True, True)
label(291, 195, "The last occupied cell", ink, 10, True)
label(291, 179, "At k = 766 one start visits (0, 461).", slate, 8.8)
label(291, 164, "At k = 767 no path crosses.", slate, 8.8)
line(px(766), py(1)+4, px(766), 149, slate)
line(px(766), 149, 295, 149, slate)
label(32, 2, "All integer resolutions from 729 through 767, with the same starting range.", slate, 9)
c.showPage()
c.save()
