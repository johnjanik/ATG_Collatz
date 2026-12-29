"""Vector illustrations for the run counts and the effect of sample size."""

import csv
from itertools import pairwise
from math import comb, log2, log10
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parents[1]
for face in ("Vera", "VeraBd"):
    name = Path(reportlab.__file__).parent / "fonts" / (face + ".ttf")
    pdfmetrics.registerFont(TTFont(face, str(name)))
ink, slate, teal, shade, rule, orange, white = map(
    HexColor,
    ("#173249", "#445D75", "#006C65", "#DBEFEA", "#CBDAE5", "#B7481C", "#FFFFFF"),
)
c = Canvas(str(ROOT / "build/run-figures.pdf"), pagesize=(476, 177), invariant=True)
c.setTitle("Simultaneous agreements of integer continuations")


def label(x, y, text, size=9, color=ink, bold=False, align="center"):
    c.setFillColor(color)
    c.setFont("VeraBd" if bold else "Vera", size)
    {"center": c.drawCentredString, "left": c.drawString, "right": c.drawRightString}[
        align
    ](x, y, str(text))


def line(x, y, u, v, color=rule, width=0.6):
    c.setLineWidth(width)
    c.setStrokeColor(color)
    c.line(x, y, u, v)


def series(pts, color, width=1.7):
    for (x, y), (u, v) in pairwise(pts):
        line(x, y, u, v, color, width)


def marker(x, y, color, size=3.2):
    c.setFillColor(color)
    c.setStrokeColor(white)
    c.setLineWidth(0.75)
    c.circle(x, y, size, fill=1, stroke=1)


def legend(x, y, color, caption):
    line(x, y, x + 14, y, color, 2)
    label(x + 18, y - 3, caption, 8.6, color, True, "left")


def rows(name):
    with (ROOT / "data" / f"run_{name}.csv").open() as f:
        yield from csv.DictReader(f)


moments = {int(row["m"]): row for row in rows("moments")}


def chart(xmin, xmax, bot, top, ticks, yticks, title, xlabel):
    def x(v):
        return 58 + (v - xmin) / (xmax - xmin) * 403

    def y(v):
        return 34 + 114 * (log10(v) - bot) / (top - bot)

    label(0, 165, title, 9.3, ink, True, "left")
    for t in ticks:
        line(x(t), 31, x(t), 34, slate)
        label(x(t), 18, t, 8.5, slate)
    for v, w in yticks:
        line(58, y(v), 461, y(v))
        label(51, y(v) - 3, w, 8.5, slate, align="right")
    label(255, 3, xlabel, 8.9, ink, True)
    return x, y


def rates():
    win = {}
    for row in rows("windows"):
        m = int(row["m"])
        g = int(moments[m]["retained"])
        v = (int(row["distinct_terminal"]) + int(row["same_terminal"])) * 2 ** int(
            row["length"]
        )
        win[m] = max(win.get(m, 0), log2(v / g**2) / m)
    x, y = chart(
        15,
        34,
        -5.55,
        -2.25,
        [15, 17, 19, 21, 23, 25, 27, 29, 31, 34],
        [(1e-3, "0.001"), (1e-4, "0.0001"), (1e-5, "0.00001")],
        "Log base 2 of ratio per m",
        "Shell exponent m",
    )
    legend(181, 168, teal, "Selected positions")
    legend(332, 168, orange, "Contiguous run")
    c.setDash(4, 2)
    line(58, y(0.001077349997), 461, y(0.001077349997), slate, 1.1)
    c.setDash()
    label(460, y(0.001077349997) + 5, "Threshold g", 8.1, slate, True, "right")
    for col, values in [
        (orange, win),
        (teal, {m: float(row["rate_retained"]) for m, row in moments.items()}),
    ]:
        pts = [(x(m), y(values[m])) for m in range(15, 35)]
        series(pts, col, 1.5)
        for a, b in pts:
            marker(a, b, col, 2.7)
    c.showPage()


def marks():
    g = int(moments[28]["retained"])
    data = [
        tuple(map(int, row.values())) for row in rows("joint") if int(row["m"]) == 28
    ]
    x, y = chart(
        1,
        12,
        -4.35,
        1.8,
        range(1, 13),
        [
            (1e-4, "0.0001"),
            (1e-3, "0.001"),
            (0.01, "0.01"),
            (0.1, "0.1"),
            (1, "1"),
            (10, "10"),
        ],
        "Excess above one at m = 28",
        "Number of selected positions",
    )
    legend(208, 168, teal, "All pairs")
    legend(324, 168, orange, "Diagonal alone")
    c.setDash(3, 2)
    line(x(2), 34, x(2), 148, slate, 1)
    label(x(2) + 6, 138, "b = 2", 8.5, slate, True, "left")
    c.setDash()
    pts = []
    for l in range(1, 13):
        den = g * g * comb(28, l)
        num = 4**l * sum((p + q) * comb(k, l) for _, a, k, p, q in data)
        pts.append((x(l), y((num - den) / den)))
    series(pts, teal, 1.8)
    for a, b in pts:
        marker(a, b, teal, 2.8)
    c.setDash(1.5, 2)
    line(x(2.4), y(4**2.4 / g), x(12), y(4**12 / g), orange, 1.7)
    c.setDash()
    c.showPage()


rates()
marks()
c.save()
