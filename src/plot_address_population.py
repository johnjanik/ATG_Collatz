"""Vector figures for the eight projections and the refined census."""

from math import log10

from reportlab.lib.colors import HexColor

from plot_continuation_summary import (
    GREEN,
    INK,
    MUTED,
    ROOT,
    RUST,
    WHITE,
    WIDTH,
    Canvas,
    line,
    rect,
    table,
    text,
)

MINT = HexColor("#DDEFEA")
WARM = HexColor("#FBE9DA")
PALE = HexColor("#EEF3F6")


def dot(c, x, y, color, r=3.4):
    c.setFillColor(color)
    c.circle(x, y, r, stroke=0, fill=1)


def rates(c):
    c.setPageSize((WIDTH, 185))
    shells = table("address_population_shells")

    def X(t):
        return 48 + (log10(t) + 7) * 68

    text(c, 0, 172, "Mean collision cost per bit", 10, INK, True)
    for a, x, t in [(GREEN, 298, "S"), (RUST, 340, "H"), (INK, 380, "Threshold")]:
        dot(c, x, 175, a)
        text(c, x + 7, 172, t, 9, a, True)
    for j in range(-7, 0):
        x = X(10**j)
        line(c, x, 24, x, 158)
        text(c, x, 9, f"1e{j}", 8, MUTED, align="center")
    for j, r in enumerate(shells):
        y = 148 - 19 * j
        text(c, 0, y - 3, "m = " + r["m"], 8.5, INK, True)
        a, b = [X(float(r[k])) for k in ("G_S", "G_H")]
        line(c, a, y, b, y, MUTED, 0.6)
        dot(c, a, y, GREEN)
        dot(c, b, y, RUST)
    x = X(0.0110695705)
    line(c, x, 24, x, 158, INK, 1.5)
    c.showPage()


def heat(c):
    c.setPageSize((WIDTH, 208))
    rows = [r for r in table("address_population_blocks") if r["set"] == "S"]
    text(c, 0, 194, "Dispersion by block", 10, INK, True)
    text(c, WIDTH, 194, "Independent uniform benchmark = 1", 8.6, MUTED, align="right")
    for j in range(8):
        text(c, 74 + j * 53.3, 173, str(j + 1), 9, INK, True, "center")
    for row in rows:
        val = float(row["F"])
        j = int(row["block"])
        x, y = (
            74 + j * 53.3,
            151 - 22 * [20, 24, 28, 32, 36, 38, 40].index(int(row["m"])),
        )
        if j == 0:
            text(c, 0, y - 3, "m = " + row["m"], 8.6, INK, True)
        fill = PALE if val < 1.15 else MINT if val < 1.5 else WARM if val < 3 else RUST
        rect(c, x - 25.5, y - 10, 51, 20, fill)
        text(
            c,
            x,
            y - 3,
            f"{val:.2f}",
            9,
            WHITE if val >= 3 else INK,
            val >= 1.5,
            "center",
        )
    c.showPage()


def eligible(c):
    c.setPageSize((WIDTH, 192))
    rows = [r for r in table("address_population_dispersion") if r["block"] == "7"]
    other = {
        r["m"]: float(r["F"])
        for r in table("address_population_blocks")
        if r["set"] == "S" and r["block"] == "7"
    }
    text(c, 0, 179, "Last block, same resolution", 10, INK, True)
    for x, color, t in [
        (230, RUST, "All eligible starts"),
        (340, GREEN, "Can still pass"),
    ]:
        dot(c, x, 182, color)
        text(c, x + 8, 179, t, 9, color, True)

    def Y(a):
        return 25 + a * 12.5

    for v in (0, 1, 3, 5, 7, 9, 11):
        line(c, 22, Y(v), 470, Y(v), MUTED if v == 1 else PALE)
        text(c, 17, Y(v) - 3, v, 8, MUTED, align="right")

    def X(m):
        return 40 + (int(m) - 20) * 20.5

    for col, color in [("S", RUST), ("Fviable", GREEN)]:
        prev = None
        for r in rows:
            m = r["m"]
            f = other[m] if col == "S" else float(r[col])
            x, y = X(m), Y(f)
            if prev:
                line(c, *prev, x, y, color, 1.7)
            prev = x, y
            dot(c, x, y, color, 3.0)
            if col == "S":
                text(c, x, 10, m, 9, INK, True, "center")
            if m == "40":
                text(
                    c,
                    x - 2,
                    y + 8 if col == "S" else y - 11,
                    f"{f:.2f}",
                    8.5,
                    color,
                    True,
                    "center",
                )
    text(c, 1, 10, "m", 9, MUTED, True)
    c.showPage()


def coarse(c):
    c.setPageSize((WIDTH, 134))
    rows = [
        r
        for r in table("address_population_screens")
        if r["refinement"] == "coarse" and int(r["m"]) >= 24
    ]
    text(c, 0, 120, "Observed divided by forecast", 10, INK, True)
    text(c, WIDTH, 120, "One unit = uniform redraw", 8.7, MUTED, align="right")
    line(c, 15, 23, WIDTH - 6, 23)
    for i, row in enumerate(rows):
        q = int(row["selected_starts"]) / float(row["forecast"])
        x = 45 + 78 * i
        rect(c, x - 20, 23, 40, q * 27, GREEN)
        text(c, x, 28 + q * 27, f"{q:.2f}", 9, INK, True, "center")
        text(c, x, 8, row["m"], 8.8, MUTED, True, "center")
    line(c, 15, 50, WIDTH - 6, 50, RUST, 1.2)
    text(c, 0, 8, "m", 9, MUTED, True)
    c.showPage()


if __name__ == "__main__":
    c = Canvas(
        str(ROOT / "build/address-population-plots.pdf"),
        invariant=1,
        pagesize=(WIDTH, 205),
    )
    for plot in [rates, heat, eligible, coarse]:
        plot(c)
    c.save()
