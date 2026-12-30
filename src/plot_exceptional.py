"""Three plots of the registered and exploratory word tests."""

from math import log10

from plot_continuation_summary import (
    GREEN,
    INK,
    MUTED,
    ROOT,
    RUST,
    TINT,
    WIDTH,
    Canvas,
    line,
    rect,
    table,
    text,
)


def graph(c, ms, ticks, y, series):
    c.setPageSize((WIDTH, 176))
    xs = [39 + 414 * (m - ms[0]) / (ms[-1] - ms[0]) for m in ms]
    for v in ticks:
        line(c, 33, y(v), 464, y(v))
        text(c, 26, y(v) - 3, v, 8.3, MUTED, align="right")
    for v, x in zip(ms, xs):
        text(c, x, 6, v, 8.4, INK, align="center")
    text(c, 12, 6, "m", 8.4, MUTED, True)
    for label, color, name_x, values, dash in series:
        text(c, name_x + 24, 159, label, 8.7, color, True)
        c.setDash([4, 3] if dash else [])
        line(c, name_x, 162, name_x + 18, 162, color, 1.7)
        for i in range(1, len(xs)):
            line(c, xs[i - 1], y(values[i - 1]), xs[i], y(values[i]), color, 1.6)
        c.setDash([])
        for x, v in zip(xs, values):
            c.setFillColor(color)
            c.circle(x, y(v), 2.6, stroke=0, fill=1)
    c.showPage()


def scores(c, rows):
    ms = [33, 35, 37, 39, 41]

    def maximum(k):
        return [
            100 * (max(float(r[k + "_max"]) for r in rows if int(r["m"]) == m) - 1)
            for m in ms
        ]

    graph(
        c,
        ms,
        [0, 2, 4, 6, 8],
        lambda v: 24 + 14 * v,
        [
            ("Max. mean", GREEN, 35, maximum("A"), False),
            ("Max. peak average", RUST, 165, maximum("P"), False),
            ("Threshold", INK, 350, [100 * (2 ** (0.00159 * m) - 1) for m in ms], True),
        ],
    )


def cells(c, rows):
    c.setPageSize((WIDTH, 151))
    text(c, 0, 134, "Share of incidences at or above 1.02", 9, INK, True)
    for i, (design, col) in enumerate([("consecutive", GREEN), ("interlaced", RUST)]):
        for k, m in enumerate([39, 41]):
            v = [
                r
                for r in rows
                if int(r["m"]) == m and int(r["block"]) < 4 and r["design"] == design
            ]
            num = sum(int(r["events"]) for r in v)
            rate = num / (20 * int(v[0]["N"]))
            y = 102 - 61 * i - 24 * k
            if k == 0:
                text(c, 0, y + 2, design.capitalize(), 8.5, col, True)
            text(c, 92, y + 2, m, 8.6, INK)
            rect(c, 117, y - 1, 290, 13, TINT)
            rect(c, 117, y - 1, 290 * rate * 100, 13, col)
            text(c, 474, y + 2, f"{rate:.4%}", 8.6, INK, True, "right")
    text(c, 117, 1, "Bars run from 0 to 1% of all incidences in blocks 0–3.", 8, MUTED)
    c.showPage()


def drift(c):
    rows = table("exceptional_drift")
    ms = [25, 27, 31, 33, 35, 37, 39, 41]

    def profile(direction):
        return [
            max(
                int(r["both_max_ppb"])
                for r in rows
                if int(r["m"]) == m and r["direction"] == direction
            )
            / 1e7
            for m in ms
        ]

    graph(
        c,
        ms,
        [0.01, 0.1, 1],
        lambda v: 42 + 45 * log10(v * 100),
        [
            ("Heavy", GREEN, 30, profile("heavy"), False),
            ("Drop", RUST, 115, profile("drop"), False),
            ("Lower of the two cutoffs (2.08)", INK, 200, [2.08] * len(ms), True),
        ],
    )


if __name__ == "__main__":
    doc = Canvas(str(ROOT / "build/exceptional-plots.pdf"), invariant=True)
    doc.setTitle("Matching words, projections and conditional bias")
    lists = table("exceptional_list_blocks")
    scores(doc, lists)
    cells(doc, lists)
    drift(doc)
    doc.save()
