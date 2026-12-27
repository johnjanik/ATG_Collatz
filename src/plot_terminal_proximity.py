"""Render the genuine-graph comparison in the parity note."""

import csv
from collections import defaultdict
from pathlib import Path
from sys import argv

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


def draw(output):
    with (Path(__file__).resolve().parents[1]/"data"/"terminal_proximity.csv").open() as f:
        rows = csv.reader(f)
        next(rows)
        total, law = defaultdict(int), defaultdict(float)
        for _, s, n, close, same, _, overlap, forced in (map(int, x) for x in rows):
            total[s] += n
            for j, p in enumerate((overlap*1e-6, same/n**2, forced*1e-6, close/n**2)):
                law[s, j] += n*p
    assert all(total[s] == 1014 for s in range(16, 32))
    fonts = Path(reportlab.__file__).parent/"fonts"
    for face in ("Vera", "VeraBd"):
        pdfmetrics.registerFont(TTFont(face, str(fonts/(face+".ttf"))))
    pdf = Canvas(str(output), pagesize=(460, 205), invariant=1)
    pdf.setTitle("Divisor proximity under four sampling rules")
    for x0, start, end, scale, step, name in (
        (32, 16, 31, 1., 25, "All tested depths"),
        (268, 22, 31, .20, 5, "Detail from digit 22"),
    ):
        x = lambda s: x0+180*(s-start)/(end-start)
        y = lambda v: 46+128*v/scale
        pdf.setFillColor(HexColor("#173249"))
        pdf.setFont("VeraBd", 10.5)
        pdf.drawString(x0, 188, name)
        pdf.setFont("Vera", 9)
        pdf.setFillColor(HexColor("#435d71"))
        pdf.setStrokeColor(HexColor("#ccd9de"))
        pdf.setLineWidth(.5)
        for value in range(0, 4*step+1, step):
            yy = y(value/100)
            pdf.drawRightString(x0-5, yy-3, f"{value}%")
            pdf.line(x0, yy, x(end), yy)
        for s in range(start, end+1, 3):
            pdf.drawCentredString(x(s), 33, str(s))
        for j, (color, dash, label) in enumerate((
            ("#8391a0", (2, 2), "Face overlap"),
            ("#703b87", (5, 2), "Equal residue"),
            ("#bd561c", (), "One face"),
            ("#006c65", (), "Independent proximity"),
        )):
            pdf.setLineWidth(1.6 if j >= 2 else 1.2)
            pdf.setStrokeColor(HexColor(color))
            pdf.setFillColor(HexColor(color))
            pdf.setDash(dash)
            xy = [(x(s), y(law[s, j]/total[s])) for s in range(start, end+1)]
            for a, b in zip(xy, xy[1:]):
                pdf.line(*a, *b)
            if j >= 2:
                for xx, yy in xy:
                    pdf.circle(xx, yy, 1.9, stroke=0, fill=1)
            if start == 16:
                at = [14, 119, 224, 315][j]
                pdf.line(at, 11, at+17, 11)
                pdf.setFont("Vera", 9)
                pdf.drawString(at+21, 8, label)
    pdf.showPage()
    pdf.save()


if __name__ == "__main__":
    draw(argv[1])
