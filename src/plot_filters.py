"""Two distinct horizontal axes for the endpoint bend and the tilt crossing."""

import csv
from math import fsum
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

root = Path(__file__).resolve().parents[1]
with (root / "data/anchor_ratios.csv").open() as stream:
    rows = list(csv.DictReader(stream))
with (root / "data/anchor_totals.csv").open() as stream:
    hist = {int(r[0]): list(map(int, r[2:])) for r in list(csv.reader(stream))[1:]}

pdf = Canvas(str(root / "build/filter-plot.pdf"), pagesize=(465, 381), invariant=True)
pdf.setTitle("Two different effects at the high end")
pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))
ink, teal, rust, gray, pale, faint = map(
    HexColor, ("#173249", "#006C65", "#B84815", "#435D71", "#CBDADC", "#E6F3F1")
)


def title(x, y, txt, color=ink, bold=False, size=8.7, center=False):
    pdf.setFont("VeraBold" if bold else "Vera", size)
    pdf.setFillColor(color)
    if center:
        pdf.drawCentredString(x, y, txt)
    else:
        pdf.drawString(x, y, txt)


def line(x, y, a, b, color=pale, width=0.6):
    pdf.setStrokeColor(color)
    pdf.setLineWidth(width)
    pdf.line(x, y, a, b)


def dot(x, y, color, r=2.7):
    pdf.setFillColor(color)
    pdf.circle(x, y, r, fill=1, stroke=0)


title(0, 365, "A    Last ten ranks at the original tilt of 0.6315", bold=True, size=11)
title(0, 349, "Unrestricted weight divided by selected weight, in millions", gray)


def xr(rank):
    return 43 + (rank - 211) * 43.3


def yr(ratio):
    return 224 + 62 * (ratio - 5.4)


pdf.setFillColor(faint)
pdf.rect(xr(218) - 16, 220, 116, 116, stroke=0, fill=1)
for y in (5.5, 6, 6.5, 7):
    title(3, yr(y) - 3, f"{y:.1f}", gray)
    line(27, yr(y), 449, yr(y))
for r in rows[-10:]:
    i = int(r["rank"])
    z = int(r["ratio_6315_e6"]) / 1e12
    x = xr(i)
    y = yr(z)
    col = teal if i >= 218 else ink
    dot(x, y, col, 3.1)
    title(x, y + 7, f"{z:.3f}", col, True, 8.1, True)
    title(x, 206, str(i), gray, False, 8.5, True)
title(30, 313, "Ranks 216 to 218 contain the two", rust, True)
title(30, 301, "largest jumps in the full chart.", rust, True)
line(206, 302, xr(217) - 7, yr(6.513) + 3, rust, 0.85)

title(
    0,
    179,
    "B    Reweight the same patterns and keep their original labels",
    bold=True,
    size=11,
)
title(
    0,
    163,
    "Ratio for pattern 218 relative to pattern 220, in percent above or below it",
    gray,
)


def xt(t):
    return 37 + 407 * (t - 0.62) / 0.03


def yt(v):
    return 36 + 6 * (v + 5)


def value(rank, t):
    return fsum(w * (t / (1 - t)) ** (j - 126) for j, w in enumerate(hist[rank]) if w)


def percent(t):
    return 100 * (value(218, t) / value(220, t) - 1)


switch = 0.6346519940745
for v in [-5, 0, 5, 10]:
    title(0, yt(v) - 3, f"{v:+d}%" if v else "0%", gray)
    line(32, yt(v), 449, yt(v), ink if not v else pale, 1 if not v else 0.6)
for j in range(7):
    t = 0.62 + 0.005 * j
    title(xt(t), 18, f"{t:.3f}", gray, False, 8.3, True)
title(240, 2, "Tilt parameter", gray, False, 8.8, True)
pdf.setDash(2, 2)
line(xt(0.6315), 31, xt(0.6315), 134, gray, 0.85)
line(xt(switch), 31, xt(switch), 134, teal, 0.85)
pdf.setDash()
for i in range(300):
    a, b = 0.62 + 0.0001 * i, 0.62 + 0.0001 * (i + 1)
    line(
        xt(a), yt(percent(a)), xt(b), yt(percent(b)), rust if a < switch else teal, 1.9
    )
dot(xt(0.6315), yt(percent(0.6315)), rust, 3.3)
dot(xt(switch), yt(0), teal, 3.3)
title(37, 142, "220 leads", rust, True, 9)
title(37, 128, "Original tilt", gray)
title(37, 116, "0.631500", ink, True)
line(93, 119, xt(0.6315) - 5, 119, gray)
title(xt(switch) + 8, 142, "218 leads", teal, True, 9)
title(xt(switch) + 8, 128, "Crossover", gray)
title(xt(switch) + 8, 116, "0.634652", ink, True)
pdf.save()
