"""Vector illustrations for the two competing estimates and the real next bits."""

import csv
from itertools import pairwise
from math import log2
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parents[1]
for face in ("Vera", "VeraBd"):
    name = Path(reportlab.__file__).parent / "fonts" / (face + ".ttf")
    pdfmetrics.registerFont(TTFont(face, str(name)))
ink, slate, teal, shade, rule, orange, white = map(
    HexColor,
    ("#173249", "#445D75", "#006C65", "#DBEFEA", "#CBDAE5", "#B7481C", "#FFFFFF"),
)
c = Canvas(
    str(ROOT / "build/four-block-figures.pdf"), pagesize=(476, 177), invariant=True
)
c.setTitle("Two bounds for the same words and forecasts from the same starts")


def label(x, y, text, size=9, color=ink, bold=False, align="center"):
    c.setFillColor(color)
    c.setFont("VeraBd" if bold else "Vera", size)
    {"center": c.drawCentredString, "left": c.drawString, "right": c.drawRightString}[
        align
    ](x, y, str(text))


def line(x, y, u, v, color=rule, width=0.6):
    c.setLineWidth(width)
    c.setStrokeColor(color)
    c.line(x, y, u, v)


def series(pts, color, width=1.7):
    for (x, y), (u, v) in pairwise(pts):
        line(x, y, u, v, color, width)


def marker(x, y, color, size=3.2):
    c.setFillColor(color)
    c.setStrokeColor(white)
    c.setLineWidth(0.75)
    c.circle(x, y, size, fill=1, stroke=1)


def legend(x, y, color, caption):
    line(x, y, x + 14, y, color, 2)
    label(x + 18, y - 3, caption, 8.6, color, True, "left")


def competing():
    # The graphic uses floating point only for placement. The checker uses rationals.
    alpha = log2(3)
    p, lam, tau = 1 / alpha, 0.6309297, 1295 / 2048
    c2, c3 = 0.000005324, 0.001238

    def odds(x):
        return log2(x / (1 - x))

    def kl(x):
        return p * log2(p / x) + (1 - p) * log2((1 - p) / (1 - x))

    upper = p * c3 + 4 * (kl(tau) - kl(lam))
    g = 4 * (odds(tau) - odds(lam)) - c3
    cross = (upper - c2) / (g + alpha) * 1e3
    binary = lambda x: c2 * 1e6 + alpha * x * 1000
    split = lambda x: upper * 1e6 - g * x * 1000
    label(0, 164, "Exponent per million bits", 10, ink, True, "left")
    legend(202, 167, orange, "Binary congruence")
    legend(339, 167, teal, "Split congruences")
    for left, lo, hi, bot, top, xticks, yticks, caption in [
        (
            31,
            0,
            1.2,
            0,
            950,
            [0, 0.3, 0.6, 0.9, 1.2],
            [0, 300, 600, 900],
            "Two upper bounds",
        ),
        (
            283,
            0.48,
            0.52,
            787.8,
            789.4,
            [0.48, 0.49, 0.50, 0.51, 0.52],
            [787.8, 788.2, 788.6, 789.0, 789.4],
            "Near the intersection",
        ),
    ]:
        x = lambda u, base=left, start=lo, length=hi - lo: (
            base + 182 * (u - start) / length
        )
        y = lambda v, start=bot, length=top - bot: 31 + 97 * (v - start) / length
        label(left, 141, caption, 9, slate, True, "left")
        for v in yticks:
            line(left, y(v), left + 182, y(v))
            label(left - 5, y(v) - 3, v, 8.1, slate, align="right")
        for u in xticks:
            line(x(u), 28, x(u), 31, slate)
            label(x(u), 17, f"{u:.2f}" if lo else u, 8.1, slate)
        c.saveState()
        clip = c.beginPath()
        clip.rect(left, 31, 182, 97)
        c.clipPath(clip, stroke=0)
        c.setDash(2, 2)
        line(x(cross), 31, x(cross), y(split(cross)), slate, 0.8)
        c.setDash()
        for f, color, a, b in [(binary, orange, lo, cross), (split, teal, cross, hi)]:
            line(x(lo), y(f(lo)), x(hi), y(f(hi)), color, 0.8)
            line(x(a), y(f(a)), x(b), y(f(b)), color, 2.3)
        c.restoreState()
        marker(x(cross), y(split(cross)), ink)
    label(
        244, 1.5, "Excess ones per thousand bits of the block  (1000 v / b)", 8.5, slate
    )
    c.showPage()


def forecasts():
    with (ROOT / "data/four_block_steps.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if int(r["m"]) == 34]
    n = int(rows[0]["score_numerator"])
    scores = [n]
    plus = [0]
    for j, row in enumerate(rows):
        a, b = int(row["score_numerator"]), int(row["signed_numerator"])
        assert int(row["j"]) == j and scores[-1] == a * (1 << j)
        scores.append((a + b) * (1 << j))
        plus.append(plus[-1] + 1000 * max(0, log2((a + b) / a)))
    signed = [1000 * log2(k / n) for k in scores]
    x = lambda j: 29 + 393 * j / 68
    y = lambda z: 30 + 113 * (z + 2.5) / 4.5
    label(0, 164, "Cumulative change in thousandths of a bit", 10, ink, True, "left")
    legend(258, 167, teal, "Signed change")
    legend(367, 167, orange, "Increases only")
    for level in [-2, -1, 0, 1, 2]:
        line(
            x(0),
            y(level),
            x(68),
            y(level),
            rule if level else slate,
            0.6 if level else 0.9,
        )
        label(x(0) - 6, y(level) - 3, level, 8.3, slate, align="right")
    for j in [0, 10, 20, 30, 40, 50, 60, 68]:
        line(x(j), 27, x(j), 30, slate)
        label(x(j), 16, j, 8.5, slate)
    for values, color in [(plus, orange), (signed, teal)]:
        series([(x(j), y(v)) for j, v in enumerate(values)], color)
        marker(x(68), y(values[-1]), color)
        label(
            x(68) + 7, y(values[-1]) - 3, f"{values[-1]:+.3f}", 9, color, True, "left"
        )
    label(227, 1.5, "Genuine continuation steps from time 68", 8.7, slate)
    c.showPage()


competing()
forecasts()
c.save()
