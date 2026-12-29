"""Residuals after fixing the common modulo-six classes and weights."""

from fractions import Fraction as F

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
    rect,
    table,
    text,
)


def chart():
    c = Canvas(
        str(ROOT / "build/conditional-h-plot.pdf"), pagesize=(WIDTH, 151), invariant=1
    )
    c.setTitle("Conditional mismatches in the complete m = 26 shell")
    text(c, 0, 138, "Observed minus reference, percentage points", 9, INK, True)
    for i, cl in enumerate([GREEN, RUST]):
        x = 319 + 81 * i
        rect(c, x, 138, 8, 8, cl)
        text(c, x + 11, 138, "Window " + str(i + 1), 8.6, cl, True)
    for m in [-0.4, -0.2, 0, 0.2]:
        y = 83 + m * 130
        text(c, 28, y - 3, f"{m:+.1f}" if m else "0", 8.5, MUTED, align="right")
        line(c, 34, y, WIDTH, y, HAIR if m else MUTED, 0.6)
    for row in table("conditional_h_probabilities"):
        if row["m"] != "26":
            continue
        diff = 100 * float(F(row["observed"]) - F(row["model"]))
        j = int(row["window"]) - 1
        d = int(row["d"])
        x = 49 + 31.6 * d
        if not j:
            text(c, x, 17, d, 8.3, MUTED, align="center")
        rect(
            c,
            x - 10 + j * 11,
            83 + min(0, 130 * diff),
            9,
            abs(diff) * 130,
            [GREEN, RUST][j],
        )
    text(c, WIDTH / 2, 3, "Mismatched letters among 13", 8.9, INK, align="center")
    c.showPage()
    c.save()


if __name__ == "__main__":
    chart()
