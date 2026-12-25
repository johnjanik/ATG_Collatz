"""Draw the actual incidence matrix of three full bins with common tails."""

from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from scattered_bins import groups

_, _, _, G, _, tables = groups(22, 14, 10)
classes = tables[5, 0]
bins = (464, 194, 14)
labels = {z: {y % G: x for x, y in classes.items() if y // G == z} for z in bins}
shared = set.intersection(*(set(col) for col in labels.values()))
all_labels = sorted(set.union(*(set(col) for col in labels.values())))
assert len(shared) == 12 and len(all_labels) == 27
for low in shared:
    words = [labels[z][low] for z in bins]
    assert [w % 32 for w in words] == [27, 23, 15] and len({w >> 5 for w in words}) == 1

root = Path(__file__).resolve().parents[1]
pdf = Canvas(str(root / "build/scatter-plot.pdf"), pagesize=(465, 198), invariant=True)
pdf.setTitle("Identical tail choices at three translated bins")
pdfmetrics.registerFont(TTFont("Vera", "Vera.ttf"))
pdfmetrics.registerFont(TTFont("VeraBold", "VeraBd.ttf"))
ink, slate, teal, tint, rust, grid = [
    HexColor(v)
    for v in ("#173249", "#435D71", "#006C65", "#DCF2ED", "#B84815", "#CFDED9")
]


def label(x, y, text, colour=ink, bold=False, size=9, align="left"):
    pdf.setFillColor(colour)
    pdf.setFont("VeraBold" if bold else "Vera", size)
    (pdf.drawString if align == "left" else pdf.drawCentredString)(x, y, str(text))


def dot(x, y, c, r=3.2):
    pdf.setFillColor(c)
    pdf.circle(x, y, r, fill=1, stroke=0)


label(3, 181, "The 12 shared tails keep their low labels", ink, True, 11)
dot(8, 162, teal)
label(17, 159, "Same tail in all three bins", slate)
dot(190, 162, rust)
label(199, 159, "Tail in a single bin", slate)
for j, z in enumerate(bins):
    y = 133 - 33 * j
    label(3, y - 3, "Bin " + str(z), ink, True)
    pdf.setStrokeColor(grid)
    pdf.setLineWidth(0.6)
    pdf.line(56, y, 463, y)
for col, low in enumerate(all_labels):
    x = 64 + col * 15
    if low in shared:
        pdf.setFillColor(tint)
        pdf.roundRect(x - 5, 58, 10, 84, 4, fill=1, stroke=0)
        pdf.setStrokeColor(teal)
        pdf.setLineWidth(0.8)
        pdf.line(x, 67, x, 133)
    for j, z in enumerate(bins):
        if low in labels[z]:
            dot(x, 133 - 33 * j, teal if low in shared else rust)
    pdf.saveState()
    pdf.translate(x + 2.5, 52)
    pdf.rotate(-90)
    label(0, 0, low, slate, size=8)
    pdf.restoreState()
label(259, 5, "Low label in increasing order", ink, True, 9, align="center")
pdf.save()
