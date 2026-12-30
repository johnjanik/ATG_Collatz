"""Vector pages, figures and numerical cross-checks for the continuation report."""

import csv
from fractions import Fraction
from math import comb, log2
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
import reportlab

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"
BUILD.mkdir(exist_ok=True)
for name, face in (("R", "Vera"), ("B", "VeraBd")):
    pdfmetrics.registerFont(
        TTFont(name, str(Path(reportlab.__file__).parent / "fonts" / (face + ".ttf")))
    )

INK, BLUE, DIM, RULE, BG, TEAL, MINT, ORANGE, PALE, WHITE = map(
    HexColor,
    (
        "#122C42",
        "#345D77",
        "#466073",
        "#CCDADD",
        "#EEF4F5",
        "#006E67",
        "#7EE2CE",
        "#A34520",
        "#FDEEE6",
        "#FFFFFF",
    ),
)
W = 484


def rows(filename, folder="data"):
    with (ROOT / folder / (filename + ".csv")).open() as f:
        return list(csv.DictReader(f))


def label(c, x, y, s, size=9, col=INK, weight="R", align=0):
    c.setFont(weight, size)
    c.setFillColor(col)
    method = [c.drawString, c.drawCentredString, c.drawRightString][align]
    method(x, y, str(s))


def box(c, x, y, w, h, col):
    c.setFillColor(col)
    c.rect(x, y, w, h, fill=1, stroke=0)


def line(c, x, y, u, v, col=RULE, w=0.6):
    c.setStrokeColor(col)
    c.setLineWidth(w)
    c.line(x, y, u, v)


def point(c, x, y, r, col):
    c.setFillColor(col)
    c.circle(x, y, r, fill=1, stroke=0)


def frames():
    c = Canvas(str(BUILD / "status-frames.pdf"), pagesize=(612, 792), invariant=True)
    groups = [
        ("Scope", 3),
        ("Evidence", 2),
        ("Integer histories", 4),
        ("Recurrence", 4),
        ("Assessment", 4),
    ]
    for p in range(1, 18):
        if p == 1:
            box(c, 0, 590, 612, 202, INK)
            box(c, 64, 741, 26, 3, MINT)
            label(
                c,
                64,
                713,
                "ARITHMETIC TENSOR GEOMETRY     /     CONSOLIDATED RESEARCH REPORT",
                9.1,
                MINT,
                "B",
            )
            label(c, 64, 662, "Collatz after Claude’s critique", 26.5, WHITE, "B")
            label(
                c,
                64,
                630,
                "From matching pairs to repeated deficits on one integer history",
                12,
                WHITE,
            )
            label(
                c,
                64,
                605,
                "Research through revision 71fda4b     /     Baseline 44c9928",
                8.7,
                MINT,
            )
        else:
            label(c, 64, 754, "ATG    /    COLLATZ", 9, TEAL, "B")
            label(c, 548, 754, "CONSOLIDATED RESEARCH REPORT", 8.3, DIM, "B", 2)
            line(c, 64, 742, 548, 742)
            i = 0
            for name, length in groups:
                if i < p <= i + length:
                    label(c, 64, 715, name.upper(), 9, TEAL, "B")
                    break
                i += length
            for j in range(1, 18):
                box(c, 548 - (18 - j) * 10, 716, 7, 3, TEAL if j == p else RULE)
        line(c, 64, 49, 548, 49)
        label(c, 64, 31, "Four-block continuation problem", 8.7, DIM)
        label(c, 548, 31, f"{p:02d}   /   17", 8.6, TEAL, "B", 2)
        c.showPage()
    c.save()


def losses(c):
    c.setPageSize((W, 133))
    values = [
        (Fraction(comb(k, 7), comb(k - d, 7)), k, d)
        for k in range(18, 127)
        for d in range(19)
        if k - d >= 7
    ]
    lo = max(a for a, _, _ in values if log2(a) < 4.05)
    hi = min(a for a, _, _ in values if log2(a) > 4.05)
    assert (lo, 58, 18) in values and (hi, 57, 18) in values
    x = lambda a: 19 + (a - 3.90) / 0.30 * 446
    label(
        c,
        0,
        121,
        "Possible losses in window 7 with seven selected letters",
        10.3,
        INK,
        "B",
    )
    a, b = map(log2, (lo, hi))
    box(c, x(a), 30, x(b) - x(a), 68, PALE)
    for r, k, d in values:
        t = log2(r)
        if 3.90 <= t <= 4.2:
            line(c, x(t), 35, x(t), 90, TEAL, 1.3)
    label(c, (x(a) + x(b)) / 2, 69, "No possible loss", 9.2, ORANGE, "B", 1)
    label(c, (x(a) + x(b)) / 2, 51, "4.011451 to 4.103430", 8.2, ORANGE, "R", 1)
    line(c, 19, 29, 465, 29)
    for i in range(7):
        t = 3.9 + 0.05 * i
        label(c, x(t), 15, f"{t:.2f}", 8.6, DIM, "R", 1)
    label(c, W / 2, 1, "Loss per pair in bits", 8.5, DIM, "B", 1)
    c.showPage()


def sync(c):
    c.setPageSize((W, 179))
    r = [
        v
        for v in rows("positions", "experiments/sync-steps/results")
        if v["sample"] == "within" and v["rule"] == "P11" and v["window"] == "all"
    ]
    assert len(r) == 18 and all(int(a["pair_visits"]) == 7 * 135542 for a in r)
    label(
        c,
        0,
        166,
        "Where two letters match under synchronization modulo six",
        10.2,
        INK,
        "B",
    )
    for x, col, s in [
        (1, TEAL, "Observed"),
        (121, DIM, "Weights only"),
        (264, ORANGE, "Weights and residues"),
    ]:
        if x == 1:
            box(c, x, 145, 10, 8, col)
        elif x == 121:
            line(c, x, 149, x + 11, 149, col, 1.6)
        else:
            point(c, x + 5, 149, 3, col)
        label(c, x + 16, 146, s, 8.5, col, "B")
    Y = lambda p: 27 + 187 * p
    for y in (0, 0.2, 0.4, 0.6):
        line(c, 36, Y(y), 479, Y(y))
        label(c, 31, Y(y) - 3, f"{y * 100:.0f}%", 8, DIM, "R", 2)
    for j, a in enumerate(r):
        x = 47 + 24.75 * j
        p = float(a["observed"])
        box(c, x - 7, 27, 14, Y(p) - 27, TEAL)
        label(c, x, 15, j + 1, 8, DIM, "R", 1)
        if j in (0, 17):
            label(
                c, x + (-5 if j else 6), Y(p) + 7, f"{p * 100:.2f}%", 8.5, TEAL, "B", 1
            )
    line(
        c,
        36,
        Y(float(r[0]["fixed_local"])),
        479,
        Y(float(r[0]["fixed_local"])),
        DIM,
        1.5,
    )
    for j, a in enumerate(r):
        x = 47 + 24.75 * j
        y = Y(float(a["boundary"]))
        point(c, x, y, 3.25, WHITE)
        point(c, x, y, 2.45, ORANGE)
    label(c, W / 2, 1, "Letter position in a 36-step window", 8.4, DIM, "B", 1)
    c.showPage()


def rectangles(c):
    c.setPageSize((W, 150))
    label(
        c,
        0,
        137,
        "Four starts, two shared past suffixes, one selection",
        10.2,
        INK,
        "B",
    )
    for x in (68, 325):
        box(c, x - 56, 17, 112, 92, BG)
    for y in (38, 88):
        for z in (38, 88):
            line(c, 86, y, 307, z, TEAL, 1.3)
    for x, side in ((68, "A"), (325, "B")):
        for j, y in enumerate((88, 38), 1):
            point(c, x, y, 15, INK)
            label(c, x, y - 3.5, f"{side}{j}", 9.5, WHITE, "B", 1)
        label(c, x, 3, "Same suffix " + side, 8.5, BLUE, "B", 1)
    label(c, 196, 114, "All four cross pairs", 8.6, TEAL, "B", 1)
    for i, s in enumerate(
        ["Each row keeps", "its own middle", "and terminal", "integers."]
    ):
        label(c, 394, 86 - 14 * i, s, 9, DIM)
    c.showPage()


def shifts(c):
    c.setPageSize((W, 128))
    r = sorted(
        (a for a in rows("recurring_deficits_shifts") if a["m"] == "60"),
        key=lambda a: -int(a["gaps"]),
    )[:5]
    label(
        c,
        0,
        115,
        "Five shifts shared by the most original gaps in both batches",
        10,
        INK,
        "B",
    )
    for i, row in enumerate(r):
        y = 91 - i * 20.4
        x = 66
        n = int(row["gaps"])
        col = TEAL if i == 0 else BLUE
        label(c, x - 10, y + 1, f"{int(row['k']):+,}", 9, INK, "B", 2)
        box(c, x, y, 368, 10, BG)
        box(c, x, y, n * 0.368, 10, col)
        label(c, 476, y + 1, n, 9, col, "B", 2)
    c.showPage()


def benchmark(c):
    c.setPageSize((W, 165))
    exact = rows("parity_splits_shells")
    vals = []
    for a in exact:
        m, n, b = map(int, (a["m"], a["N"], a["B"]))
        k = next(k for k in range(2 * m + 1) if 3 ** (5 * k + 7 * m) >= 1 << (20 * m))
        fair = Fraction(sum(comb(2 * m, j) for j in range(k, 2 * m + 1)), 2 ** (2 * m))
        vals.append((m, float((Fraction(b, n) - fair) * 10**6)))
    assert len(vals) == 9 and 0.90 < vals[-1][1] < 0.92
    label(c, 0, 152, "Exact high fraction minus the fair binomial tail", 10.4, INK, "B")
    label(c, 0, 136, "Difference in parts per million of eligible starts", 8.8, DIM)
    base = 65
    for v in [-250, 0, 250, 500]:
        y = base + 0.114 * v
        line(c, 42, y, 478, y, DIM if not v else RULE, 0.8)
        label(c, 36, y - 3, str(v), 8.3, DIM, "R", 2)
    for i, (m, v) in enumerate(vals):
        x = 66 + 48.5 * i
        y = base + 0.114 * v
        col = TEAL if v >= 0 else ORANGE
        box(c, x - 11, min(base, y), 22, abs(y - base), col)
        label(c, x, y + (5 if v >= 0 else -12), f"{v:+.1f}", 8.2, col, "B", 1)
        label(c, x, 7, f"{m}", 8.5, DIM, "B", 1)
    label(c, 18, 7, "m", 8.8, INK, "B")
    c.showPage()


if __name__ == "__main__":
    frames()
    c = Canvas(str(BUILD / "status-charts.pdf"), invariant=True)
    for chart in (losses, sync, rectangles, shifts, benchmark):
        chart(c)
    c.save()
