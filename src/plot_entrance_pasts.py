"""Vector figures for the preregistered study of entrance occupation."""

from collections import Counter
from itertools import pairwise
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


def forecasts(c):
    c.setPageSize((WIDTH, 176))
    text(c, 0, 162, "Combinations by shell", 10, INK, True)
    for offset, name, color in (
        (251, "Observed", GREEN),
        (338, "Uniform forecast", INK),
    ):
        rect(c, offset, 163, 11, 5, color)
        text(c, offset + 16, 162, name, 8.2, color, True)
    x = lambda v: 36 + v * 1.78
    for k in (0, 50, 100, 150, 200):
        line(c, x(k), 15, x(k), 148)
        text(c, x(k), 3, k, 8, MUTED, align="center")
    for j, row in enumerate(table("entrance_forecasts")[6:12]):
        y = 132 - 22 * j
        text(c, 18, y + 2, row["m"], 9, INK, True, "right")
        for field, offset, color in (("genuine_R", 8, GREEN), ("prediction", 0, INK)):
            n = float(row[field])
            rect(c, 36, y + offset, n * 1.78, 5.5, color)
            num = f"{n:g}" if field == "genuine_R" else f"{n:.2f}"
            text(c, x(n) + 4, y + offset - 0.2, num, 7.6, color, True)


def simulation(c):
    c.setPageSize((WIDTH, 205))
    text(c, 0, 191, "Fraction of draws in each 40-ticket interval", 10, INK, True)
    text(c, WIDTH, 191, "10,000 draws per model", 8.5, MUTED, align="right")
    rows = table("entrance_simulation")
    x = lambda v: 32 + v * 0.296
    y = lambda v: 28 + v * 0.105
    for k in (0, 400, 800, 1200):
        line(c, 32, y(k), WIDTH, y(k))
        text(c, 26, y(k) - 2, f"{k // 100}%", 8, MUTED, align="right")
    for i, (model, label, color) in enumerate(
        [("ambient", "Uniform", INK), ("half", "Half depth", GREEN)]
    ):
        bins = Counter()
        for r in rows:
            if r["population"] == model:
                bins[int(r["tickets"]) // 40] += int(r["trials"])
        for k in range(36):
            rect(c, x(40 * k) + i * 5.4 + 0.7, 28, 5.1, bins[k] * 0.105, color)
        rect(c, 280 + 90 * i, 164, 11, 6, color)
        text(c, 296 + 90 * i, 163, label, 8.4, color, True)
    for k in range(0, 1401, 200):
        text(c, x(k), 14, f"{k:,}", 8, MUTED, align="center")
    c.setDash(3, 2)
    line(c, x(224), 28, x(224), 158, RUST, 1.1)
    c.setDash()
    text(c, x(224), 163, "Observed 224", 8.3, RUST, True, "center")


def depth(c):
    c.setPageSize((WIDTH, 255))
    text(c, 0, 241, "Pooled counts as the earlier orbit is restored", 10, INK, True)
    text(c, WIDTH, 241, "Log scale", 8.5, MUTED, align="right")
    rows = table("entrance_remaining")[:13][::-1]
    x = lambda j: 53 + 29.5 * j
    y = lambda v: 36 + (log10(v) - 2) * 14.5
    for h in range(2, 13, 2):
        line(c, 42, y(10**h), WIDTH - 3, y(10**h))
        text(
            c,
            37,
            y(10**h) - 3,
            ["100", "10k", "1M", "100M", "10B", "1T"][h // 2 - 1],
            8,
            MUTED,
            align="right",
        )
    for i, r in enumerate(rows):
        text(c, x(i), 21, r["missing"], 8, MUTED, align="center")
    text(c, WIDTH / 2, 4, "Earlier odd steps still missing", 8.4, MUTED, align="center")
    for key, color, end in (("tickets", INK, "224"), ("entrances", GREEN, "1,107")):
        pts = [(x(i), y(int(r[key]))) for i, r in enumerate(rows)]
        for a, b in pairwise(pts):
            line(c, *a, *b, color, 1.6)
        for xx, yy in pts:
            c.setFillColor(color)
            c.circle(xx, yy, 2.2, fill=1, stroke=0)
        text(c, pts[-1][0] + 7, pts[-1][1] - 2.4, end, 8.6, color, True)
    for x0, name, color in (
        (54, "Combinations", INK),
        (210, "Distinct entrances", GREEN),
    ):
        line(c, x0, 219, x0 + 13, 219, color, 2)
        text(c, x0 + 19, 216, name, 8.6, color, True)


if __name__ == "__main__":
    c = Canvas(str(ROOT / "build/entrance-plots.pdf"), invariant=1)
    for fn in (forecasts, simulation, depth):
        fn(c)
        c.showPage()
    c.save()
