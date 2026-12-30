"""Plot true-to-averaged counts and distinguish endpoint reweighting."""

from itertools import pairwise
from math import log2

from plot_continuation_summary import (
    GREEN,
    HAIR,
    INK,
    MUTED,
    ROOT,
    RUST,
    WIDTH,
    Canvas,
    line,
    table,
    text,
)


def series(c, pts, color, width=1.55):
    for a, b in pairwise(pts):
        line(c, *a, *b, color, width)
    c.setFillColor(color)
    for p in pts:
        c.circle(*p, 2.2, fill=1, stroke=0)


def shells(c):
    c.setPageSize((WIDTH, 189))
    text(c, 0, 175, "Exact joins divided by the averaged count", 10, INK, True)
    text(c, WIDTH, 175, "One point per complete shell", 8.7, MUTED, align="right")
    X = lambda x: 39 + 30 * (x - 10)
    Y = lambda y: 31 + 85 * y
    for t in [0, 0.5, 1, 1.5]:
        line(c, 30, Y(t), WIDTH - 8, Y(t), MUTED if t == 1 else HAIR)
        text(c, 24, Y(t) - 3, f"{t:.1f}", 8.6, MUTED, align="right")
    pts = []
    for row in table("middle_trits_shells"):
        i = int(row["m"])
        pts.append((X(i), Y(int(row["H"]) / float(row["smooth"]))))
        text(c, X(i), 16, i, 8.2, MUTED, align="center")
    text(c, 244, 2, "Shell exponent m", 8.5, MUTED, align="center")
    series(c, pts, GREEN)
    text(c, 456, 135, "1.024", 8.5, GREEN, True, "right")
    line(c, 449, 131, 458, 122, GREEN)
    c.showPage()


def scores(c):
    c.setPageSize((WIDTH, 213))
    text(c, 0, 199, "Accumulated change in bits", 10, INK, True)
    text(c, WIDTH, 199, "m = 24, past weight 31", 8.7, MUTED, align="right")
    X = lambda i: 38 + 26.1 * i
    Y = lambda t: 102 + 32 * t
    for col, x, label in [
        (RUST, 36, "Local log ratio"),
        (GREEN, 170, "Net along true joins"),
        (INK, 332, "Total count ratio"),
    ]:
        line(c, x, 181, x + 13, 181, col, 1.8)
        text(c, x + 17, 178, label, 8.6, col, True)
    for t in [-2, -1, 0, 1, 2]:
        line(c, 30, Y(t), WIDTH - 7, Y(t), HAIR)
        text(c, 23, Y(t) - 3, t, 8.6, MUTED, align="right")
    rows = [
        r for r in table("middle_trits_levels") if r["m"] == "24" and r["v"] == "31"
    ]
    raw, net, actual = [], [], []
    a = b = 0.0
    for i, row in enumerate(rows):
        text(c, X(i), 18, i, 8.4, MUTED, align="center")
        raw.append((X(i), Y(a)))
        net.append((X(i), Y(b)))
        actual.append((X(i), Y(log2(float(row["smooth"]) / float(rows[0]["smooth"])))))
        a += float(row["log_R"])
        b += float(row["net"])
    for pts, color in [(raw, RUST), (net, GREEN), (actual, INK)]:
        series(c, pts, color, 1.35)
    text(c, 245, 3, "Number of resolved ternary digits", 8.6, MUTED, align="center")
    text(c, X(12) - 4, 56, "-1.911", 8.5, GREEN, True, "center")
    text(c, X(16) - 12, 158, "+2.052", 8.5, RUST, True, "right")
    text(c, X(16) - 4, 112, "+0.020", 8.5, INK, True, "right")
    c.showPage()


if __name__ == "__main__":
    pdf = Canvas(str(ROOT / "build/middle-trits-plots.pdf"), invariant=1)
    pdf.setTitle("Exact joins and trit changes")
    shells(pdf)
    scores(pdf)
    pdf.save()
