"""Draw the cover, diagrams and data plots for the single-volume synthesis."""
import csv
import math
from math import cos, erf, log2, pi, sin, sqrt
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "build" / "synthesis-art.pdf"
INK, TEAL, RUST = "#142e43", "#006b63", "#a44424"
SLATE, LIGHT, PALE, SAND = "#455f72", "#cad8da", "#ebf5f2", "#fbf1e9"


def rows(name):
    with (ROOT / "data" / (name + ".csv")).open() as stream:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(stream)]


def line(c, points, col=TEAL, width=1.2, dash=False):
    c.setStrokeColor(HexColor(col))
    c.setLineWidth(width)
    c.setDash([2, 3] if dash else [])
    path = c.beginPath()
    path.moveTo(*points[0])
    for pt in points[1:]:
        path.lineTo(*pt)
    c.drawPath(path)


def label(c, x, y, txt, col=INK, size=9, side="left", bold=False):
    c.setFillColor(HexColor(col))
    c.setFont("VeraBold" if bold else "Vera", size * .94)
    {"left": c.drawString, "center": c.drawCentredString,
     "right": c.drawRightString}[side](x, y, txt)


def dot(c, x, y, color, radius=2):
    c.setFillColor(HexColor(color))
    c.circle(x, y, radius, stroke=0, fill=1)


def cover(c):
    # A ruled toroidal illustration of repeated windings, not a manifold model.
    c.setPageSize((612, 792))
    c.setFillColor(HexColor("#f8fbfa"))
    c.rect(0, 0, 612, 792, stroke=0, fill=1)
    c.setFillColor(HexColor(INK))
    c.rect(0, 0, 612, 163, stroke=0, fill=1)
    line(c, [(0, 163), (612, 163)], TEAL, 4)

    def point(t, a):
        r = 178 + 58 * cos(2 * t + a)
        x = r * cos(t)
        y = .54 * r * sin(t) + 65 * sin(2 * t + a)
        return 306 + x * .985 - .17 * y, 353 + .17 * x + .985 * y

    for j in range(90):
        col = (INK, TEAL, "#298d83", "#88b9af", "#afcaca", "#cd8057")[j // 15]
        line(c, [point(t * pi / 240, j * pi / 45) for t in range(481)], col, .49)
    for j in range(6):
        t = pi * j / 3
        line(c, [point(t, a * pi / 90) for a in range(181)], INK, .7)
        dot(c, *point(t, .9), RUST, 3.1)
    c.showPage()


def logic(c):
    c.setPageSize((472, 195))

    def node(x, y, w, title, desc, fill=PALE):
        c.setFillColor(HexColor(fill))
        c.roundRect(x, y, w, 45, 5, stroke=0, fill=1)
        label(c, x + w / 2, y + 26, title, INK, 10, "center", True)
        label(c, x + w / 2, y + 11, desc, SLATE, 8.6, "center")

    def arrow(x, y, end):
        line(c, [(x, y), (end, y)])
        line(c, [(end - 5, y + 3), (end, y), (end - 5, y - 3)])

    node(0, 145, 132, "Uniform price", "45 per bit sought", SAND)
    arrow(132, 167, 168)
    node(168, 145, 137, "Address count", "exponent < 0.946")
    node(0, 74, 132, "Direct count", "exponent < 0.933503")
    arrow(132, 96, 168)
    node(168, 74, 137, "Distinct visits", "uniform occupation")
    arrow(305, 96, 340)
    node(340, 74, 132, "Strip time", "small starting range")
    line(c, [(406, 74), (406, 49)], SLATE, 1.2, True)
    line(c, [(236, 145), (236, 119)], SLATE, 1.2, True)
    node(0, 4, 132, "Collatz conjecture", "every start reaches 1", SAND)
    arrow(132, 26, 168)
    node(168, 4, 304, "First-wrap vanishing for all starts", "equivalent to speed avoidance and the recurrence test", SAND)
    label(c, 341, 168, "OPEN HYPOTHESES", RUST, 8.4, bold=True)
    label(c, 341, 156, "in pale orange", SLATE, 8.8)
    c.showPage()


def axes(c, box, xticks, yticks, title, ymin=None, ymax=None):
    x, y, w, h = box
    lo = yticks[0] if ymin is None else ymin
    hi = yticks[-1] if ymax is None else ymax

    def at(a, b):
        return (x + w * (a - xticks[0]) / (xticks[-1] - xticks[0]),
                y + h * (b - lo) / (hi - lo))

    label(c, x, y + h + 9, title, INK, 9, bold=True)
    for b in yticks:
        yy = at(0, b)[1]
        line(c, [(x, yy), (x + w, yy)], LIGHT, .6)
        label(c, x - 6, yy - 3, f"{b:g}", SLATE, 8.3, "right")
    for a in xticks:
        xx = at(a, 0)[0]
        label(c, xx, y - 12, f"{a:g}", SLATE, 8.3, "center")
        line(c, [(xx, y - 3), (xx, y)], SLATE, .5)
    return at


def legend(c, x, y, text, col):
    line(c, [(x, y + 3), (x + 14, y + 3)], col, 1.6)
    label(c, x + 18, y, text, col, 8.7, bold=True)


def addresses(c):
    c.setPageSize((472, 155))
    at = axes(c, (28, 18, 433, 111), list(range(8, 23, 2)), [.8, 1, 1.2, 1.4, 1.6],
              "Ratio to mean by block length", .68, 1.76)
    for i, (key, col, title) in enumerate([("max_over_mean", TEAL, "Maximum"),
                                           ("normalized_32_root", RUST, "32nd root"),
                                           ("h_1", INK, "Address 1")]):
        pts = [at(r["m"], r[key] / (r["mean"] if key == "h_1" else 1))
               for r in rows("address_counts")]
        line(c, pts, col)
        for pt in pts:
            dot(c, *pt, col)
        legend(c, 212 + i * 86, 138, title, col)
    c.showPage()


def scores(c):
    c.setPageSize((472, 151))
    a = sorted(r["ratio_e6"] / 1e12 for r in rows("recurring_scores"))
    left = axes(c, (15, 17, 244, 108), [1, 50, 100, 150, 200, 220], [0, 2, 4, 6],
                "Weight ratio in millions by sorted rank", 0, 7.3)
    right = axes(c, (306, 17, 154, 108), list(range(216, 221)), [6, 6.5, 7],
                 "Last five ranks", 5.95, 7.08)
    for i, v in enumerate(a, 1):
        dot(c, *left(i, v), RUST if i > 215 else TEAL, 1.45)
        if i > 215:
            line(c, [right(i, 6), right(i, v)], RUST, .9)
            dot(c, *right(i, v), RUST, 2.65)
    c.showPage()


def trees(c):
    c.setPageSize((472, 148))
    for p, center, color in [(2, 101, TEAL), (3, 371, RUST)]:
        def point(j, v):
            return center + 194 * ((v + .5) / p ** j - .5), 115 - 29 * j

        label(c, center, 135, "Binary input" if p == 2 else "Ternary output",
              color, 10, "center", True)
        for j in range(1, 4):
            for v in range(p ** j):
                line(c, [point(j - 1, v // p), point(j, v)], LIGHT, .9)
        for j in range(1, 4):
            line(c, [point(j - 1, p ** (j - 1) - 1), point(j, p ** j - 1)], color, 2)
        for j in range(4):
            for v in range(p ** j):
                dot(c, *point(j, v), color if v == p ** j - 1 else SLATE,
                    3.2 if v == p ** j - 1 else 1.95)
        label(c, center, 5, "7 modulo 8" if p == 2 else "26 modulo 27",
              color, 9.8, "center", True)
    label(c, 236, 84, "8y = 27x + 19", INK, 9.3, "center", True)
    line(c, [(197, 68), (275, 68), (269, 72)], TEAL, 1.3)
    line(c, [(275, 68), (269, 64)], TEAL, 1.3)
    c.showPage()


def island(c):
    c.setPageSize((472, 198))
    at = axes(c, (26, 20, 190, 133), [0, 10, 20, 30, 37], [438, 444, 450, 456, 461],
              "Rows by division residue", 437, 462)
    for r in rows("island_cells"):
        col = (TEAL if r["even_visits"] else RUST) if r["odd_visits"] else INK
        dot(c, *at(r["r2"], r["r3"]), col, 2.15)
    for i, (txt, col) in enumerate([("Mixed", TEAL), ("Even", INK), ("Odd", RUST)]):
        dot(c, 29 + i * 62, 186, col, 2.7)
        label(c, 36 + i * 62, 183, txt, col, 9, bold=True)
    at = axes(c, (265, 20, 196, 133), [729, 740, 750, 760, 767], [0, 50, 100, 150, 200, 250],
              "Counts by resolution", 0, 265)
    for i, (key, col) in enumerate([("cells", TEAL), ("starts", RUST)]):
        legend(c, 265 + i * 75, 183, key.capitalize(), col)
        line(c, [at(r["k"], r[key]) for r in rows("island_scales")], col, 1.6)
    c.showPage()


def clock(c):
    c.setPageSize((472, 160))
    at = axes(c, (26, 18, 434, 116), [-20, -10, 0, 10, 20], [0, .1, .2, .3, .4],
              "Predicted fraction by signed time offset", 0, .43)
    a = log2(3)
    descent = 1 / (1 - a / 2)
    scale = sqrt(2) * a * descent ** 1.5 / 2
    for i, (shift, col) in enumerate([(0, SLATE), (descent - 1, TEAL)]):
        pts = []
        for t in range(-200, 201):
            x = abs(t / 10) + shift
            pts.append(at(t / 10, (erf((sqrt(20) - x) / scale)
                                   - erf((-sqrt(20) - x) / scale)) / 2))
        line(c, pts, col, 1.6)
        legend(c, 254 + i * 95, 143, ["Unshifted", "Test minimum"][i], col)
    c.showPage()


def scan(c):
    c.setPageSize((472, 182))
    at = axes(c, (26, 17, 435, 139), [5, 10, 15, 20, 25, 28], [0, 100, 200, 300, 400, 500],
              "Divisions by height shell", 0, 535)
    line(c, [at(b, 19 * (b - 1)) for b in [5, 28]], RUST, 1.6)
    for r in rows("resolution_scan"):
        dot(c, *at(r["bits"], r["last_time"]), TEAL, 2.7)
    legend(c, 198, 165, "Necessary lower edge", RUST)
    dot(c, 356, 168, TEAL, 2.7)
    label(c, 363, 165, "Observed maximum", TEAL, 8.7, bold=True)
    c.showPage()


def levels(c):
    """Four finite suspension circles and their projections of the mark 26."""
    c.setPageSize((472, 128))
    # Coordinates follow the quotient p_N of the leaf through zero.
    for a, b, degree in [(89, 38, 2), (89, 90, 3)]:
        for left, right, k in [((390, 64), (260, b), degree),
                               ((212, b), (a, 64), 6 // degree)]:
            x, y = right
            c.saveState()
            c.translate(x, y)
            dx, dy = left[0] - x, left[1] - y
            c.rotate(math.degrees(math.atan2(dy, dx)))
            line(c, [(0, 0), (math.hypot(dx, dy), 0)], TEAL, 1.1)
            line(c, [(5, 3), (0, 0), (5, -3)], TEAL, 1.1)
            c.restoreState()
            mid = (x + left[0]) / 2
            label(c, mid, (y + left[1]) / 2 + (7 if b > 64 else -13),
                  f"{k}-fold", TEAL, 9, "center", True)
    for x, y, n in [(56, 64, 6), (236, 96, 12), (236, 32, 18), (423, 64, 36)]:
        radius = 20 if n in [12, 18] else 26
        c.setStrokeColor(HexColor(INK))
        c.setLineWidth(.95)
        c.circle(x, y, radius, fill=0)
        for tick in range(n):
            a = 2 * pi * tick / n
            cord = [(x + r * sin(a), y + r * cos(a)) for r in (radius - 2, radius + 2.5)]
            line(c, cord, INK, .75)
            if tick == 26 % n:
                dot(c, x + radius * sin(a), y + radius * cos(a), RUST, 3.45)
        label(c, x, y + 2, f"N = {n}", INK, 8.5, "center", True)
        label(c, x, y - 10, str(26 % n), RUST, 9.1, "center", True)
    c.showPage()



def main():
    OUT.parent.mkdir(exist_ok=True)
    pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
    pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))
    c = Canvas(str(OUT), invariant=True, pageCompression=1, initialFontName="Vera")
    for fig in (cover, logic, addresses, scores, trees, island, clock, scan, levels):
        fig(c)
    c.save()


if __name__ == "__main__":
    main()
