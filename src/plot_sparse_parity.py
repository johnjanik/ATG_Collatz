"""Vector figures for the sparse parity paper."""

import csv
import itertools
from math import log2, log10, sqrt
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

OUT = Path("build/sparse-parity")
OUT.mkdir(exist_ok=True)
for key, face in [("B", "VeraBd"), ("R", "Vera")]:
    pdfmetrics.registerFont(
        TTFont(key, str(Path(reportlab.__file__).parent / "fonts" / (face + ".ttf")))
    )
navy, teal, ink, muted, border, pale, sky, white, rust = [
    HexColor(s)
    for s in (
        "#0E2B42",
        "#006E63",
        "#0D3045",
        "#476173",
        "#BCD0D8",
        "#E6F4F1",
        "#EFF4F8",
        "#FFFFFF",
        "#994621",
    )
]


def txt(c, x, y, s, size, color=ink, font="R", align=0):
    c.setFillColor(color)
    c.setFont(font, size)
    [c.drawString, c.drawCentredString, c.drawRightString][align](x, y, s)


def panel(c, x, y, w, h, color):
    c.setFillColor(color)
    c.rect(x, y, w, h, stroke=0, fill=1)


def line(c, x, y, x2, y2, color=border, width=0.6):
    c.setStrokeColor(color)
    c.setLineWidth(width)
    c.line(x, y, x2, y2)


def data(name):
    with Path(f"data/sparse_parity_{name}.csv").open() as f:
        return list(csv.DictReader(f))


def series(c, points, col):
    for prev, pt in itertools.pairwise(points):
        line(c, *prev, *pt, col, 1.3)
    c.setFillColor(col)
    for x, y in points:
        c.circle(x, y, 2.3, stroke=0, fill=1)


c = Canvas(str(OUT / "figures.pdf"), pagesize=(488, 140), invariant=True)
c.setTitle("Sparse parity and recurring Collatz imbalances")
txt(c, 0, 124, "Graph marks required, in units of m", 10, navy, "B")
txt(c, 488, 124, "Different tests", 8, muted, "R", 2)
for i, (name, threshold) in enumerate(
    [
        ("Prior signed drift", 0.0015),
        ("Original parity rate", 0.008),
        ("Sharp parity rate", 0.0105),
        ("High rows alone", 0.0137),
    ]
):
    y = 97 - 27 * i
    txt(c, 0, y - 3, name, 9, ink)
    panel(c, 117, y - 5, 300, 10, sky)
    panel(c, 117, y - 5, 300 * threshold / 0.014, 10, muted if i == 0 else teal)
    txt(c, 486, y - 3, f"{threshold:.4f}", 9, ink, "B", 2)
c.showPage()


def exponent(s):
    d = 0.001
    z = 2 * d / (s + sqrt(s * s - 4 * d * (1 - d)))
    return (
        -d * log2(d)
        - (1 - d) * log2(1 - d)
        - (1 + s) / 2 * log2(1 + z)
        - (1 - s) / 2 * log2(1 - z)
        + d * log2(z)
    )


c.setPageSize((488, 206))
txt(c, 0, 193, "Decay exponent per continuation bit", 10, navy, "B")
txt(c, 488, 193, "Even selector density 0.001", 8, muted, "R", 2)


def xp(u):
    return 53 + (u - 0.4) * 2070


def yp(b):
    return 38 + (b - 0.002) * 58000


theta = 2 / log2(3) - 0.7
for a, b in ((0.4, 1 - theta), (theta, 0.6)):
    panel(c, xp(a), 38, xp(b) - xp(a), 134, pale)
for v in (0.002, 0.003, 0.004):
    line(c, 53, yp(v), 467, yp(v))
    txt(c, 46, yp(v) - 3, f"{v:.3f}", 8, muted, "R", 2)
for v in (0.4, 0.44, 0.48, 0.52, 0.56, 0.6):
    txt(c, xp(v), 24, f"{v:.2f}", 8, muted, "R", 1)
for a, b in ((0.4, 0.468), (0.532, 0.6)):
    pts = [
        (xp(a + (b - a) * i / 150), yp(exponent(abs(1 - 2 * (a + (b - a) * i / 150)))))
        for i in range(151)
    ]
    for z1, z2 in itertools.pairwise(pts):
        line(c, *z1, *z2, teal, 1.8)
line(c, 53, yp(0.003064698329), 467, yp(0.003064698329), rust, 1)
for v in (1 - theta, theta):
    c.setFillColor(rust)
    c.circle(xp(v), yp(0.003064698329), 3, stroke=0, fill=1)
txt(c, 260, 144, "Central bound", 9, muted, "B", 1)
txt(c, 260, 131, "at least 0.004225", 8, muted, "R", 1)
txt(c, 260, yp(0.003064698329) + 6, "Threshold rate", 8, rust, "B", 1)
txt(c, 92, 149, "Reflected", 8, teal, "B", 1)
txt(c, 427, 149, "High", 8, teal, "B", 1)
txt(c, 260, 3, "Continuation weight / length", 9, ink, "B", 1)
c.showPage()

scores = data("scores")
stats = data("selector_stats")
lengths = [1000, 2000, 3000, 4000, 6000, 8000]
c.setPageSize((488, 217))
txt(c, 0, 204, "Magnitude of three averages", 10, navy, "B")
txt(c, 488, 204, "Fixed-weight batch 0", 8, muted, "R", 2)
for name, col, x in [
    ("Mean |mask bias|", rust, 0),
    ("Mean |polynomial|", muted, 149),
    ("|Mean signed polynomial|", teal, 302),
]:
    panel(c, x, 181, 9, 9, col)
    txt(c, x + 14, 182, name, 8, ink)
for i in range(0, 31, 5):
    line(c, 43, 165 - i * 4.4, 478, 165 - i * 4.4)
    txt(c, 36, 162 - i * 4.4, "1" if i == 0 else f"1e−{i}", 8, muted, "R", 2)
for arr, k, col in [
    (stats, "mean_absolute", rust),
    (scores, "absolute", muted),
    (scores, "signed", teal),
]:
    values = {
        int(r["m"]): abs(float(r[k]))
        for r in arr
        if r["kind"] == "slice" and r["batch"] == "0"
    }
    series(
        c,
        [(49 + (m - 1000) * 0.06, 165 + 4.4 * log10(values[m])) for m in lengths],
        col,
    )
for m in lengths:
    txt(c, 49 + (m - 1000) * 0.06, 17, str(m), 8, muted, "R", 1)
txt(c, 260, 1, "m", 8, muted, "B", 1)
c.showPage()
c.setPageSize((488, 168))
txt(c, 0, 154, "Signed scores on the fair-word scale", 10, navy, "B")
txt(c, 488, 154, "Dots show individual families", 8, muted, "R", 2)
by_m = {
    m: [float(r["Z"]) for r in scores if int(r["m"]) == m and r["kind"] == "family"]
    for m in lengths
}
bound = max(4, int(max(abs(z) for a in by_m.values() for z in a)) + 1)
for v in [-bound, 0, bound]:
    line(
        c, 33, 82 + v * 54 / bound, 485, 82 + v * 54 / bound, navy if v == 0 else border
    )
    txt(c, 25, 79 + v * 54 / bound, str(v), 8, muted, "R", 2)
for i, m in enumerate(lengths):
    x = 69 + 76 * i
    txt(c, x, 11, str(m), 8, muted, "R", 1)
    for t, z in enumerate(by_m[m]):
        c.setFillColor(teal if z > 0 else rust)
        c.circle(x + 3.4 * (t - 7.5), 82 + z * 54 / bound, 2, stroke=0, fill=1)
c.showPage()
c.save()
