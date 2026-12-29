"""Vector graphics for the summary of the four continuation papers."""

import csv
from math import comb, sqrt
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parents[1]
for face in ["Vera", "VeraBd"]:
    file = Path(reportlab.__file__).parent / "fonts" / (face + ".ttf")
    pdfmetrics.registerFont(TTFont(face, str(file)))
INK, MUTED, GREEN, RUST, HAIR, TINT, WHITE = map(
    HexColor,
    ("#132F44", "#435D70", "#006C65", "#B14922", "#CBDADD", "#E9F5F2", "#FFFFFF"),
)
WIDTH = 476


def table(name):
    with (ROOT / "data" / f"{name}.csv").open() as f:
        return list(csv.DictReader(f))


def text(c, x, y, value, size=9, color=INK, bold=False, align="left"):
    c.setFillColor(color)
    c.setFont("VeraBd" if bold else "Vera", size)
    {"left": c.drawString, "right": c.drawRightString, "center": c.drawCentredString}[
        align
    ](x, y, str(value))


def line(c, x, y, u, v, color=HAIR, width=0.65):
    c.setStrokeColor(color)
    c.setLineWidth(width)
    c.line(x, y, u, v)


def rect(c, x, y, w, h, color):
    c.setFillColor(color)
    c.rect(x, y, w, h, stroke=0, fill=1)


def composition(c):
    """Separate original groups with distinct starting gains in both bars."""
    c.setPageSize((WIDTH, 136))
    row = next(r for r in table("four_block_shells") if r["m"] == "34")
    for x, col, title in [
        (0, GREEN, "43 to 47 odd inputs"),
        (229, RUST, "48 or more odd inputs"),
    ]:
        rect(c, x, 120, 10, 10, col)
        text(c, x + 15, 120, title, 9.2, col, True)
    for t, label, y in [(2, "Through 68 steps", 82), (4, "Through 136 steps", 25)]:
        count = int(row[f"H{t}"])
        low = int(row[f"low{t}"])
        high = int(row[f"high{t}"])
        assert low + high == count
        text(c, 0, y + 12, label, 9.3, INK, True)
        text(c, 0, y - 2, f"{count:,} starts", 9, MUTED)
        left = 121
        w = (WIDTH - left) * low / count
        rect(c, left, y - 4, w, 24, GREEN)
        rect(c, left + w, y - 4, WIDTH - left - w, 24, RUST)
        for u, num in [(left + 5, low), (WIDTH - 5, high)]:
            text(
                c,
                u,
                y + 4,
                f"{num / count:.1%}",
                8.6,
                WHITE,
                True,
                "left" if num == low else "right",
            )
            text(
                c,
                u,
                y - 17,
                f"{num:,}",
                8.5,
                MUTED,
                False,
                "left" if num == low else "right",
            )
    line(c, 0, 55, WIDTH, 55)
    c.showPage()


def runs(c):
    """Recompute the two exact parity words for the example at m=18."""
    c.setPageSize((WIDTH, 107))

    def read(n):
        states = [n]
        for _ in range(72):
            x = states[-1]
            states.append((3 * x + 1) // 2 if x & 1 else x // 2)
        return states[36:]

    a, b = read(317999), read(353435)
    assert (a[0], b[0], a[36], b[36]) == (435650, 1452593, 5371499, 221114)
    match = [a[i] % 4 == b[i] % 4 for i in range(0, 36, 2)]
    assert sum(match) == 13
    text(c, 0, 94, "Start", 8.7, MUTED, True)
    text(c, 1, 68, "317999", 9.3, INK, True)
    text(c, 1, 47, "353435", 9.3, INK, True)
    text(c, 0, 21, "Run", 8.7, MUTED, True)
    step = 23.3
    for j, yes in enumerate(match):
        left = 55 + step * j
        center = left + step / 2
        if yes:
            rect(c, left, 41, step, 44, TINT)
        text(c, center, 94, j, 8.3, MUTED, align="center")
        for x, y in [(a, 68), (b, 47)]:
            letter = f"{x[2 * j] & 1}{x[2 * j + 1] & 1}"
            text(c, center, y, letter, 10, GREEN if yes else MUTED, yes, "center")
    i = 0
    while i < len(match):
        if not match[i]:
            i += 1
            continue
        j = i + 1
        while j < len(match) and match[j]:
            j += 1
        rect(c, 55 + step * i, 30, step * (j - i), 4, GREEN)
        text(c, 55 + step * (i + j) / 2, 13, f"{j - i}", 9.5, GREEN, True, "center")
        i = j
    c.showPage()


def samples(c):
    """Wilson intervals for the start-level pass probability divided by the exact fair tail."""
    c.setPageSize((WIDTH, 184))
    rows = [r for r in table("scatter_shells") if r["mode"] == "sample"]
    assert len(rows) == 6

    def x(t):
        return 267 + (t - 0.65) * 242

    for u, title in [
        (19, "m"),
        (56, "Cut"),
        (106, "Pass"),
        (176, "Observed"),
        (230, "Fair"),
    ]:
        text(c, u, 169, title, 8.6, INK, True, "right")
    text(c, 373, 169, "Observed / fair", 8.6, INK, True, "center")
    line(c, 0, 161, WIDTH, 161)
    for t in [0.7, 0.85, 1, 1.15, 1.3, 1.45]:
        line(c, x(t), 21, x(t), 156, RUST if t == 1 else HAIR, 1.1 if t == 1 else 0.45)
        text(c, x(t), 6, f"{t:.2f}", 8.0, RUST if t == 1 else MUTED, t == 1, "center")
    for j, r in enumerate(rows):
        m, n, k = map(int, (r["m"], r["eligible"], r["heavy"]))
        assert n == 4096
        cut = next(a for a in range(2 * m + 1) if 3 ** (5 * a + 7 * m) >= 2 ** (20 * m))
        fair = sum(comb(2 * m, i) for i in range(cut, 2 * m + 1)) / 2 ** (2 * m)
        rate = k / n
        z = 1.96
        center = (rate + z * z / (2 * n)) / (1 + z * z / n)
        halfwidth = (
            z * sqrt(rate * (1 - rate) / n + z * z / (4 * n * n)) / (1 + z * z / n)
        )
        lo, hi = (center - halfwidth) / fair, (center + halfwidth) / fair
        assert 0.65 < lo < rate / fair < hi < 1.45
        y = 143 - 22 * j
        for u, value in [
            (19, m),
            (56, cut),
            (106, k),
            (176, f"{rate:.2%}"),
            (230, f"{fair:.2%}"),
        ]:
            text(c, u, y - 3, value, 9.3, GREEN if u == 176 else INK, u == 176, "right")
        line(c, x(lo), y, x(hi), y, GREEN, 1.4)
        for t in [lo, hi]:
            line(c, x(t), y - 3.2, x(t), y + 3.2, GREEN, 1.2)
        c.setFillColor(GREEN)
        c.setStrokeColor(WHITE)
        c.setLineWidth(0.65)
        c.circle(x(rate / fair), y, 3.5, stroke=1, fill=1)
    c.showPage()


def main():
    c = Canvas(str(ROOT / "build/continuation-summary-figures.pdf"), invariant=True)
    c.setTitle("Collatz continuation counts and comparisons")
    for plot in (composition, runs, samples):
        plot(c)
    c.save()


if __name__ == "__main__":
    main()
