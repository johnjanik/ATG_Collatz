"""Tail functions of exact ten-anchor list coverage in the fresh m=96 run."""

from itertools import groupby
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from ten_intersections import read


def draw():
    for name, font in [("R", "Vera"), ("B", "VeraBd")]:
        pdfmetrics.registerFont(
            TTFont(
                name, str(Path(reportlab.__file__).parent / "fonts" / (font + ".ttf"))
            )
        )
    ink, teal, red, guide, grey = [
        HexColor(v) for v in ("#0E2B42", "#006E63", "#AB4114", "#C5D6DE", "#476173")
    ]
    c = Canvas(
        "build/partner-coverage/figures.pdf", pagesize=(488, 239), invariant=True
    )
    rows = read("data/partner-coverage/96/coverage.csv")

    def label(x, y, s, size=9, col=grey, align="mid", font="R"):
        c.setFillColor(col)
        c.setFont(font, size)
        {"mid": c.drawCentredString, "left": c.drawString, "right": c.drawRightString}[
            align
        ](x, y, s)

    label(0, 228, "Share of anchors at or above each threshold", 11, ink, "left", "B")
    label(487, 228, "Fresh prefixes, m = 96", 9, grey, "right")

    def X(v):
        return 36 + 430 * v

    def Y(v):
        return 36 + 152 * v

    for i in range(5):
        h = i / 4
        c.setStrokeColor(guide if i else grey)
        c.setLineWidth(0.55)
        c.line(X(0), Y(h), X(1), Y(h))
        label(30, Y(h) - 3, f"{h:.0%}", 8.5, align="right")
        label(X(h), 21, f"{h:.0%}", 8.5)
    label(X(0.5), 3, "Minimum fraction of lists extending to ten anchors", 9, ink)
    c.setStrokeColor(grey)
    c.setDash(2, 2)
    c.line(X(0.75), Y(0), X(0.75), Y(1))
    c.setDash()
    for k, (typ, high) in enumerate([(0, False), (0, True), (1, False), (1, True)]):
        col = red if typ else teal
        name = ["Persistent, all", "Persistent, high", "Type 1, all", "Type 1, high"][k]
        x = [22, 148, 278, 388][k]
        c.setLineWidth(1.7)
        c.setStrokeColor(col)
        if high:
            c.setDash(4, 2)
        c.line(x, 207, x + 17, 207)
        label(x + 22, 204, name, 9, col, "left")
        vals = sorted(
            r["ten"] / r["lists"]
            for r in rows
            if r["matched"]
            and r["type"] == typ
            and r["lists"]
            and (not high or r["high"])
        )
        p = c.beginPath()
        p.moveTo(X(0), Y(1))
        n = len(vals)
        for v, g in groupby(vals):
            p.lineTo(X(v), Y(n / len(vals)))
            n -= sum(1 for _ in g)
            p.lineTo(X(v), Y(n / len(vals)))
        c.drawPath(p)
        c.setDash()
        if k == 0:
            share = sum(v >= 0.75 for v in vals) / len(vals)
            c.setFillColor(teal)
            c.circle(X(0.75), Y(share), 3.5, fill=1, stroke=0)
            label(X(0.75) + 8, Y(share) + 4, f"{share:.2%}", 9, teal, "left", "B")
    c.showPage()
    c.save()


if __name__ == "__main__":
    draw()
