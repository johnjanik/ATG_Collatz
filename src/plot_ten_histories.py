"""Vector diagrams and signed balances for the fixed-weight witness."""

from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from ten_intersections import read

for name, font in [("R", "Vera"), ("B", "VeraBd")]:
    pdfmetrics.registerFont(
        TTFont(name, str(Path(reportlab.__file__).parent / "fonts" / (font + ".ttf")))
    )
navy, teal, grey, rust, bg, light = [
    HexColor(x)
    for x in ("#0E2B42", "#006E63", "#476173", "#A4401B", "#EFF4F8", "#B8D2DA")
]
c = Canvas("build/ten-histories/figures.pdf", pagesize=(488, 268), invariant=True)


def txt(x, y, s, size=9, col=navy, bold=False):
    c.setFont("B" if bold else "R", size)
    c.setFillColor(col)
    c.drawCentredString(x, y, s)


def dot(x, y, r, col):
    c.setFillColor(col)
    c.circle(x, y, r, stroke=0, fill=1)


tests = {
    (r["j"], r["gap"]): (r["P"] - r["N"]) / (r["P"] + r["N"])
    for r in read("data/ten96/ten_tests.csv")
}
w = read("data/ten96/ten_witness.csv")
for j, key in enumerate(["g", "h"]):
    x0 = 24 + 241 * j
    txt(
        x0 + 103,
        254,
        ["First change, queries 0 to 1", "Second change, queries 1 to 2"][j],
        10,
        teal,
        True,
    )

    def coord(t, x0=x0):
        return x0 + (t + 0.20) * 290

    for tick in [-0.2, 0, 0.2, 0.4, 0.5]:
        c.setStrokeColor(light if tick else grey)
        c.setLineWidth(0.4 if tick else 0.95)
        c.line(coord(tick), 30, coord(tick), 239)
        txt(coord(tick), 16, f"{100 * tick:.0f}%", 8, grey)
    for i, row in enumerate(w):
        y = 231 - 12 * i
        g = row[key]
        a, b = coord(tests[j, g]), coord(tests[j + 1, g])
        c.setStrokeColor(light)
        c.setLineWidth(1.5)
        c.line(a, y, b, y)
        dot(a, y, 2.7, rust)
        dot(b, y, 2.7, teal)
        if j == 0:
            txt(7, y - 2.7, str(i + 1), 7.5, grey)
c.showPage()
c.setPageSize((488, 160))
for i, title in enumerate(
    ["Ten anchors", "Twelve selected partners", "Further partners"]
):
    txt([83, 264, 425][i], 140, title, 9.6, navy, True)
for j in range(3):
    y = 116 - j * 27
    for i in range(10):
        dot(16 + 15 * i, y, 4.8, rust if i == 0 else teal)
    for i in range(12):
        dot(173 + 16 * i, y, 4.8, rust if i == 0 else teal)
    for i in range(6):
        dot(389 + 14 * i, y, 4.8, grey)
    txt(477, y - 2, "...", 8, grey)
for x, col, lab in [
    (12, rust, "Exact offset"),
    (130, teal, "Growing modulus"),
    (302, grey, "Fixed modulus"),
]:
    dot(x, 28, 4.8, col)
    c.setFillColor(navy)
    c.setFont("R", 9.5)
    c.drawString(x + 10, 24.5, lab)
c.save()
