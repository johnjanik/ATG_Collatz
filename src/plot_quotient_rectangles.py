"""Vector figure for the four-corner census at m=36."""

from itertools import pairwise
from math import log10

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


def plot(c):
    data = {
        int(row["length"]): row
        for row in table("quotient_rectangles")
        if row["m"] == "36"
    }
    c.setPageSize((WIDTH, 226))
    text(
        c,
        0,
        211,
        "Ordered quadruples counted once per passing selection",
        10,
        INK,
        True,
    )
    text(c, WIDTH, 211, "m = 36", 9, MUTED, align="right")
    series = [
        ("tickets", "Common positions", GREEN, 0),
        ("trace", "Equal letter matches", INK, 154),
        ("binary", "Equal first-bit matches", RUST, 318),
    ]
    for k, name, color, offset in series:
        line(c, offset, 193, offset + 12, 193, color, 1.9)
        text(c, offset + 16, 190, name, 8.4, color, True)
    x = lambda t: 52 + 56 * (t - 20)
    y = lambda t: 36 + 16.8 * log10(t)
    for j, label in [(0, "1"), (2, "100"), (4, "10,000"), (6, "1M"), (8, "100M")]:
        line(c, 41, y(10**j), WIDTH - 3, y(10**j), HAIR)
        text(c, 36, y(10**j) - 3, label, 8, MUTED, align="right")
    c.setDash(2, 2)
    line(c, x(24), 30, x(24), 177, MUTED)
    c.setDash()
    for t in range(20, 28):
        text(c, x(t), 19, t, 8.7, INK if t == 24 else MUTED, t == 24, "center")
    for key, _, color, _ in series:
        points = [
            (x(t), y(int(data[t][key]))) for t in range(20, 28) if int(data[t][key])
        ]
        for a, b in pairwise(points):
            line(c, *a, *b, color, 1.6)
        c.setFillColor(color)
        for a, b in points:
            c.circle(a, b, 2.25, fill=1, stroke=0)
        text(
            c,
            x(24) + 5,
            y(int(data[24][key])) + 5,
            f"{int(data[24][key]):,}",
            8.5,
            color,
            True,
        )
    text(
        c,
        WIDTH / 2,
        2,
        "Length of the common past suffix on each side",
        8.8,
        MUTED,
        align="center",
    )
    c.showPage()


if __name__ == "__main__":
    canvas = Canvas(str(ROOT / "build/quotient-rectangles-plots.pdf"), invariant=1)
    canvas.setTitle("Four-corner tests across suffix lengths")
    plot(canvas)
    canvas.save()
