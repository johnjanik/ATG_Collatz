"""Vector figures for scattered Collatz runs and integer samples."""

import csv
from itertools import pairwise
from math import comb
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
c = Canvas(str(ROOT / "build/scatter-figures.pdf"), pagesize=(476, 177), invariant=True)
c.setTitle("Scattered runs on one integer pair")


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


def rect(x, y, w, h, col):
    c.setFillColor(col)
    c.rect(x, y, w, h, fill=1, stroke=0)


def example():
    def bits(y):
        out = []
        for _ in range(36):
            out.append(str(y & 1))
            y = (3 * y + 1) // 2 if y & 1 else y // 2
        return out

    a, b = bits(435650), bits(1452593)
    label(0, 162, "Continuation of the two starts at m = 18", 10, ink, True, "left")
    for name, y in [
        ("Letter", 137),
        ("317999", 110),
        ("353435", 85),
        ("Match", 59),
        ("Selected", 29),
    ]:
        label(1, y, name, 9, slate, True, "left")
    for j in range(18):
        x = 54 + 23.4 * j
        hit = j in (3, 7, 10, 13, 16)
        yes = a[2 * j : 2 * j + 2] == b[2 * j : 2 * j + 2]
        if yes:
            rect(x, 79, 22, 47, shade)
        label(x + 11, 137, j, 8, slate)
        for seq, y in [(a, 110), (b, 85)]:
            label(
                x + 11,
                y,
                "".join(seq[2 * j : 2 * j + 2]),
                10,
                teal if yes else ink,
                yes,
            )
        if yes:
            rect(x, 60, 23.4, 6, teal)
        if hit:
            marker(x + 11, 32, orange, 4.5)
    line(54, 48, 474, 48)
    label(54, 3, "Five selections hit three different runs.", 9, ink, True, "left")
    c.showPage()


def table(name):
    with (ROOT / "data" / f"scatter_{name}.csv").open() as f:
        yield from csv.DictReader(f)


def comparison():
    rows = list(table("runs"))
    sample = [r for r in table("shells") if r["mode"] == "sample"]
    label(
        0,
        164,
        "Fraction of matching selections that hit b distinct runs",
        10,
        ink,
        True,
        "left",
    )
    legend(193, 144, teal, "All retained pairs")
    legend(339, 144, orange, "Both passing")

    def y(v):
        return 30 + 300 * (v - 0.6)

    for tick in [0.6, 0.7, 0.8, 0.9]:
        line(38, y(tick), 473, y(tick))
        label(32, y(tick) - 3, f"{100 * tick:.0f}%", 8.6, slate, align="right")
    for field, color in [("all_pairs", teal), ("heavy_pairs", orange)]:
        pts = []
        for j, s in enumerate(sample):
            m, k = int(s["m"]), int(s["b"])
            values = [int(r[field]) for r in rows if int(r["m"]) == m]
            x = 65 + 76 * j
            pts.append((x, y(values[-1] / sum(values))))
            if field == "all_pairs":
                label(x, 15, k, 8.5, ink)
        series(pts, color)
        for x, v in pts:
            marker(x, v, color, 3.6)
    label(248, 1, "Number of selected positions b", 8.7, ink, True)
    c.showPage()


def spread():
    rows = [row for row in table("splits") if row["m"] == "126"]

    def y(v):
        return 30 + 315 * (v - 0.8)

    label(0, 163, "Sampled collision ratio at m = 126", 10, ink, True, "left")
    label(474, 163, "126 starts in the cyclic order", 8.5, slate, True, "right")
    for t in [0.8, 0.9, 1, 1.1]:
        line(36, y(t), 474, y(t), rule if t != 1 else slate, 1 if t == 1 else 0.6)
        label(30, y(t) - 3, f"{t:.1f}", 8.5, slate, align="right")
    for i in range(8):
        vs = sorted(
            int(r["all_pairs"]) * 4**7 / (4096 * 4095 * comb(126 - i, 7 - i))
            for r in rows
            if int(r["fixed"]) == i
        )
        x = 64 + 55 * i
        line(x, y(vs[0]), x, y(vs[-1]), teal, 1.3)
        for v in [vs[0], vs[-1]]:
            line(x - 5, y(v), x + 5, y(v), teal, 1.3)
        rect(x - 7, y(vs[31]), 14, y(vs[94]) - y(vs[31]), teal)
        marker(x, y((vs[62] + vs[63]) / 2), orange, 3.6)
        label(x, 15, i, 8.5, ink)
    label(250, 1, "Number of fixed positions r", 8.7, ink, True)
    c.showPage()


example()
comparison()
spread()
c.save()
