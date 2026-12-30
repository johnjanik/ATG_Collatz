"""The two registered comparisons, the scale diagrams and the exploratory distance census."""

from math import log10

from plot_continuation_summary import (
    GREEN,
    INK,
    MUTED,
    ROOT,
    RUST,
    WIDTH,
    Canvas,
    line,
    rect,
    table,
    text,
)


def comparison(c, rows):
    c.setPageSize((WIDTH, 172))
    text(c, 0, 158, "Common labels per ticket, summed over tickets", 10, INK, True)
    for k in range(3, 12):
        x = 41 + (k - 3) * 41
        line(c, x, 18, x, 133)
        text(c, x, 5, k, 8, MUTED, align="center")
    text(c, 415, 5, "log base 10", 8, MUTED)
    text(c, 0, 138, "M", 9, MUTED, True)
    for x, caption, color in [
        (58, "Separate cuts", RUST),
        (184, "One path", GREEN),
        (307, "After deletion", INK),
    ]:
        rect(c, x, 140, 7, 7, color)
        text(c, x + 12, 139, caption, 8.4, color, True)
    for i, M in enumerate([1, 2, 3, 6, 36]):
        y = 120 - i * 23
        text(c, 17, y - 3, M, 9, INK, True, "right")

        def at(v):
            return 41 + 41 * (log10(int(v)) - 3)

        jp, pr = rows[0, M, "joint"], rows[0, M, "product"]
        left, right = at(jp["tickets"]), at(pr["tickets"])
        line(c, left, y, right, y, MUTED, 1)
        for x, dy, col in [(left, -2.5, GREEN), (right, 2.5, RUST)]:
            c.setFillColor(col)
            c.circle(x, y + dy, 2.9, fill=1, stroke=0)
        if int(jp["core"]):
            x = at(jp["core"])
            line(c, x, y, left, y - 2.5)
            rect(c, x - 2.6, y - 2.6, 5.2, 5.2, INK)
        else:
            text(c, 26, y - 3, "0", 8, INK, True)


def forecast(c, rows):
    c.setPageSize((WIDTH, 164))
    text(c, 0, 149, "Observed / predicted at modulus six", 10, INK, True)
    text(c, 365, 149, "Observed count", 9, INK, True)
    for k in (85, 90, 95, 100, 105, 110, 115):
        x = 33 + (k - 85) * 10.3
        line(c, x, 18, x, 141, INK if k == 100 else MUTED, 1 if k == 100 else 0.28)
        text(c, x, 5, f"{k / 100:.2f}", 8, MUTED, align="center")
    for i, m in enumerate(range(18, 24)):
        row = rows[m, 6, "joint"]
        val = float(row["ratio"])
        y = 131 - 20 * i
        left = 33 + 15 * 10.3
        right = left + 1030 * (val - 1)
        text(c, 16, y - 3, m, 9, INK, True, "right")
        color = GREEN if val > 1 else RUST
        rect(c, min(left, right), y - 4, abs(left - right), 8, color)
        text(
            c,
            right + (5 if val > 1 else -5),
            y - 3,
            f"{val:.3f}",
            8,
            color,
            True,
            "left" if val > 1 else "right",
        )
        text(c, 454, y - 3, f"{int(row['tickets']):,}", 9, INK, False, "right")


def timeline(c, rows):
    c.setPageSize((WIDTH, 97))
    text(c, 0, 83, "One integer orbit through the four blocks", 10, INK, True)
    left = 20
    step = 109
    for start, end, col in ((0, 1.31, GREEN), (1.31, 2, RUST), (2, 4, INK)):
        line(c, left + start * step, 41, left + end * step, 41, col, 3.6)
    for pos, head, value in (
        (0, "Start", "0"),
        (0.3275, "a", "0.33"),
        (0.655, "c", "0.66"),
        (1.31, "X", "1.31"),
        (2, "Y", "2"),
        (4, "Z", "4"),
    ):
        x = left + step * pos
        line(c, x, 34, x, 48, INK, 1.1)
        text(c, x, 54, head, 9, INK, True, "center")
        text(c, x, 19, value, 8, MUTED, False, "center")
    for pos, name, col in (
        (0.655, "Earlier cuts", GREEN),
        (1.655, "Suffix", RUST),
        (3, "Continuation", INK),
    ):
        text(c, left + step * pos, 1, name, 8.5, col, True, "center")
    text(c, WIDTH, 83, "Time in units of m, rounded", 8, MUTED, False, "right")


def coverage(c, rows):
    c.setPageSize((WIDTH, 102))
    text(c, 0, 89, "Scale intervals when the entrance height is small", 10, INK, True)
    for x, caption in [(0, "0"), (0.3275, "a"), (0.655, "c"), (1.31, "t"), (2, "2")]:
        px = 10 + 228 * x
        line(c, px, 21, px, 79)
        text(c, px, 7, caption, 9, INK, True, "center")
    for start, end, col, name in (
        (0.1725, 0.3275, GREEN, "0.155"),
        (0.5, 0.655, GREEN, "0.155"),
        (1.31, 2, RUST, "0.69"),
    ):
        rect(c, 10 + 228 * start, 34, (end - start) * 228, 12, col)
        text(c, 10 + 228 * (start + end) / 2, 54, name, 9, col, True, "center")
    line(c, 10, 25, 466, 25, MUTED, 0.6)


def windows(c, rows):
    c.setPageSize((WIDTH, 147))
    text(c, 0, 135, "Pairs by minimum distance", 10, INK, True)
    for x, name, col in (
        (215, "One interval", INK),
        (333, "Up to two intervals", GREEN),
    ):
        rect(c, x, 135, 8, 7, col)
        text(c, x + 13, 135, name, 8.5, col, True)
    data = table("sync_windows")
    for n in (0, 200, 400, 600, 800):
        y = 18 + n / 8
        line(c, 33, y, WIDTH, y)
        text(c, 25, y - 3, n, 8, MUTED, False, "right")
    for d in range(11):
        x = 54 + d * 40
        text(c, x, 4, d, 8.5, INK, True, "center")
        for dx, name, col in ((-12, "one", INK), (1, "up_to_two", GREEN)):
            count = sum(int(row["pairs"]) for row in data if int(row[name]) == d)
            rect(c, x + dx, 18, 11, count / 8, col)


if __name__ == "__main__":
    d = {(int(r["m"]), int(r["M"]), r["kind"]): r for r in table("sync_forecasts")}
    canvas = Canvas(str(ROOT / "build/sync-plots.pdf"), invariant=1)
    for plot in (comparison, forecast, timeline, coverage, windows):
        plot(canvas, d)
        canvas.showPage()
    canvas.save()
