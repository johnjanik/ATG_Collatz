"""Precision matrices on seven paths, and exponents from long runs."""

import csv
from pathlib import Path

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parents[1]

fonts = Path(reportlab.__file__).resolve().parent / "fonts"
for face in ("Vera", "VeraBd"):
    pdfmetrics.registerFont(TTFont(face, str(fonts / (face + ".ttf"))))
ink, teal, orange, grid, pale, slate, shade = map(
    HexColor,
    ["#173249", "#006C65", "#BD461C", "#CDDAE3", "#EAF4F3", "#465C6C", "#FBE5D6"],
)
pdf = Canvas(
    str(ROOT / "build/precision-figures.pdf"), pagesize=(476, 259), invariant=True
)
pdf.setTitle("Shared precisions and boundary exponents")


def label(x, y, s, size=9, color=slate, align="left", bold=False):
    pdf.setFillColor(color)
    pdf.setFont("VeraBd" if bold else "Vera", size)
    out = {
        "left": pdf.drawString,
        "right": pdf.drawRightString,
        "center": pdf.drawCentredString,
    }
    out[align](x, y, str(s))


def line(x, y, u, v, color=grid, width=0.5):
    pdf.setLineWidth(width)
    pdf.setStrokeColor(color)
    pdf.line(x, y, u, v)


def rows(name):
    with (ROOT / "data" / (name + ".csv")).open() as source:
        return list(csv.DictReader(source))


def fill(x, y, w, h, color):
    pdf.setFillColor(color)
    pdf.rect(x, y, w, h, stroke=0, fill=1)


pairs = rows("precision_pairs")
labels = [(u["word"], u["x"]) for u in pairs if u["word"] == u["other"]]
look = {(u["word"], u["other"]): u for u in pairs}
for off, key, title, accent, colors in [
        (0, "bits", "Binary input agreement", teal,
         ["#F0F6F5", "#E2F1EF", "#C5EAE5", "#A1DAD3", "#76C7BE", "#49ABA2",
          "#278A83", "#08726C", "#00625F", "#004E50"]),
        (245, "trits", "Ternary output agreement", orange,
         ["#FBF4EC", "#FAD6B5", "#F7B27C", "#E88652", "#BC5325", "#A13D13", "#833416"])]:
    label(off+2, 243, title, 11.3, accent, bold=True)
    label(off+2, 226, "Shared low " + key + " by starting integer", 8.5)
    label(off+2, 204, "Word", 8, ink, bold=True)
    for i, (w, x) in enumerate(labels):
        y = 174-24*i
        label(off+1, y+8.3, w, 8, slate)
        label(off+55, y+8, x, 8, ink, "right", True)
        label(off+71+24*i, 204, x, 8, ink, "center", True)
        for j, (v, _) in enumerate(labels):
            value = int(look[w, v][key])
            a = off+59+24*j
            fill(a, y, 23, 23, HexColor(colors[value]))
            label(a+11.5, y+8, value, 9.5,
                  HexColor("#FFFFFF") if value >= (6 if key == "bits" else 4) else ink,
                  "center", True)
line(239, 25, 239, 250)
label(238, 7, "The diagonal gives the full depth of each observation.", 8.8, slate, "center")
pdf.showPage()

label(3, 243, "Decay of the missed fraction after scaling by H", 12, ink, bold=True)
label(3, 226, "Lower endpoint of the measured exponent per odd step", 9)
base, top = 39, 211


def coord(v):
    return base + (top - base)*v/0.105


for k in range(6):
    v = 0.02*k
    y = coord(v)
    line(35, y, 472, y)
    label(29, y-2.5, "%.2f" % v, 8, slate, "right")
for i, u in enumerate(rows("precision_runs")):
    m = int(u["depth"])
    rate = int(u["lower_exponent"])/m
    x = 93+107*i
    y = coord(rate)
    fill(x-28, base, 56, y-base, teal)
    label(x, y+5, "%.4f" % rate, 9, teal, "center", True)
    label(x, base-14, f"{m:,}", 9, ink, "center", True)
y = coord(0.04)
pdf.setDash(4, 2)
line(35, y, 472, y, orange, 1.6)
pdf.setDash()
fill(174, y-7.2, 153, 14.4, HexColor("#FFF1E8"))
label(250.5, y-3, "Proposed exponent   0.0400", 8.6, orange, "center", True)
label(250, 4, "First depth M", 9, ink, "center")
pdf.showPage()
pdf.save()
