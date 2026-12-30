"""Vector plots of split recurrence, conditional sample size and signed scores."""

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


def rows(name):
    return [
        {k: int(x) for k, x in row.items()} for row in table("parity_splits_" + name)
    ]


SUMMARY = {(v["m"], v["block"]): v for v in rows("summary")}
SCORES = rows("scores")
LEVELS = rows("levels")


def chart(c, labels, ticks, y, curves, unit):
    c.setPageSize((WIDTH, 184))
    loc = [47 + i * 409 / (len(labels) - 1) for i in range(len(labels))]
    for tick in ticks:
        line(c, 39, y(tick), 465, y(tick))
        text(c, 32, y(tick) - 3, tick, 8.5, MUTED, align="right")
    text(c, 2, 6, unit, 8.3, INK, True)
    for x, s in zip(loc, labels):
        text(c, x, 6, s, 8.5, MUTED, align="center")
    for label, start, col, values, dash in curves:
        c.setDash([3, 2] if dash else [])
        line(c, start, 170, start + 18, 170, col, 1.7)
        text(c, start + 23, 167, label, 8.5, col, True)
        for i in range(1, len(loc)):
            line(c, loc[i - 1], y(values[i - 1]), loc[i], y(values[i]), col, 1.7)
        c.setDash([])
        c.setFillColor(col)
        for x, v in zip(loc, values):
            c.circle(x, y(v), 2.4, stroke=0, fill=1)
    c.showPage()


def repeat(c):
    ms = [32, 34, 36, 38, 40]

    def values(j, key):
        return [SUMMARY[m, j][key] * 100 / SUMMARY[m, j]["eligible"] for m in ms]

    chart(
        c,
        ms,
        [0, 25, 50, 75, 100],
        lambda y: 25 + 1.24 * y,
        [
            ("First, 25 bits", 32, GREEN, values(8, "full_both"), False),
            ("Last, 25 bits", 143, RUST, values(9, "full_both"), False),
            ("First, 17", 267, GREEN, values(8, "early_both"), True),
            ("Last, 17", 371, RUST, values(9, "early_both"), True),
        ],
        "m",
    )


def visits(c):
    def curve(j, o):
        return [
            v["above"] * 100 / SUMMARY[40, j]["eligible"]
            for v in LEVELS
            if v["m"] == 40
            and v["block"] == j
            and v["reverse"] == o
            and v["level"] >= 15
        ]

    chart(
        c,
        list(range(15, 26)),
        [0, 10, 20, 30, 40],
        lambda y: 25 + 2.88 * y,
        [
            ("First, forward", 10, GREEN, curve(8, 0), False),
            ("First, reverse", 126, GREEN, curve(8, 1), True),
            ("Last, forward", 245, RUST, curve(9, 0), False),
            ("Last, reverse", 365, RUST, curve(9, 1), True),
        ],
        "Level",
    )


def controls(c):
    c.setPageSize((WIDTH, 168))
    for x, lab, col in [(158, "First 26 bits", GREEN), (297, "Last 26 bits", RUST)]:
        rect(c, x, 147, 10, 10, col)
        text(c, x + 15, 148, lab, 8.9, col, True)
    for i, (key, label) in enumerate(
        [
            ("full_both", "Both directions"),
            ("cut0_three", "Add greedy order"),
            ("cut1_three", "Discount one vote"),
            ("cut8_three", "Discount eight votes"),
        ]
    ):
        y = 125 - 33 * i
        text(c, 0, y - 6, label, 9, INK, True)
        for j, col in [(8, GREEN), (9, RUST)]:
            row = SUMMARY[40, j]
            rate = row[key] / row["eligible"]
            v = y - 13 * (j - 8)
            rect(c, 141, v, 258, 9, TINT)
            rect(c, 141, v, 258 * rate / 0.4, 9, col)
            text(c, 475, v, f"{rate:.4%}", 8.7, col, True, "right")
    c.showPage()


def scores(c):
    ms = list(range(26, 43, 2))

    def val(k):
        return [
            sum(v[k] for v in SCORES if v["m"] == m) / SUMMARY[m, 0]["N"] ** 2
            for m in ms
        ]

    chart(
        c,
        ms,
        [0.002, 0.005, 0.01, 0.02, 0.05, 0.1],
        lambda y: 32 + 67 * log10(y / 0.002),
        [
            ("Forward", 35, MUTED, val("forward"), True),
            ("Both directions", 161, RUST, val("two"), False),
            ("Include greedy order", 307, GREEN, val("three"), False),
        ],
        "m",
    )


if __name__ == "__main__":
    doc = Canvas(str(ROOT / "build/parity-split-plots.pdf"), invariant=True)
    doc.setTitle("Repeated parity imbalances")
    for plot in (repeat, visits, controls, scores):
        plot(doc)
    doc.save()
