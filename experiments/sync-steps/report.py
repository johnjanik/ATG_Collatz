"""Render the standalone numerical report from the CSV ledgers."""

from pathlib import Path
import os
from math import log2, fsum
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from core import read, OUT

ROOT = Path(__file__).resolve().parent

fonts = Path("/usr/share/fonts/truetype")
for name, file in [
    ("D", "dejavu/DejaVuSans.ttf"),
    ("B", "dejavu/DejaVuSans-Bold.ttf"),
    ("S", "liberation/LiberationSerif-Regular.ttf"),
    ("SB", "liberation/LiberationSerif-Bold.ttf"),
]:
    pdfmetrics.registerFont(TTFont(name, str(fonts / file)))
pdfmetrics.registerFontFamily("D", normal="D", bold="B")
out = Path(
    os.environ.get("REPORT", ROOT.parent / "pdf" / "collatz-synchronization.pdf")
)
out.parent.mkdir(parents=True, exist_ok=True)
W, H = 612, 792
c = canvas.Canvas(str(out), pagesize=(W, H), invariant=1)
c.setTitle("Synchronized Collatz histories and quantized losses")
c.setCreator("ATG Collatz numerical study")
c.setSubject("Arithmetic conditions, loss per test and the probability of each step")
c.setAuthor("ATG Collatz • numerical study")
ink = "#152E40"
teal = "#006B65"
navy = "#1F4E73"
red = "#AD4625"
muted = "#4B6371"
line = "#D7E3E4"
pale = "#F1F6F6"
ice = "#E1F1EF"
sand = "#F9EEE6"
white = "#FFFFFF"
l = 46
r = 566
w = 520


def col(k):
    return HexColor(k)


def txt(x, y, t, sz=10, f="D", color=ink, align="left"):
    t = str(t)
    c.setFont(f, sz)
    c.setFillColor(col(color))
    width = pdfmetrics.stringWidth(t, f, sz)
    assert (
        x + (width if align == "left" else (width / 2 if align == "center" else 0))
        < W - 10
    ), (t, x, y, width)
    {"left": c.drawString, "right": c.drawRightString, "center": c.drawCentredString}[
        align
    ](x, H - y, t)


def box(x, y, width, h, color):
    c.setFillColor(col(color))
    c.rect(x, H - y - h, width, h, fill=1, stroke=0)


def rule(x, y, x2, y2, color=line, th=0.7):
    c.setLineWidth(th)
    c.setStrokeColor(col(color))
    c.line(x, H - y, x2, H - y2)


def dot(x, y, size, color, stroke=None):
    c.setLineWidth(1.35)
    c.setFillColor(col(color))
    c.setStrokeColor(col(stroke or color))
    c.circle(x, H - y, size, stroke=bool(stroke), fill=True)


def para(y, text, x=l, width=w, size=10.6, leading=15.4, color=ink, limit=745):
    p = Paragraph(
        text,
        ParagraphStyle(
            "body",
            fontName="D",
            fontSize=size,
            leading=leading,
            textColor=col(color),
            splitLongWords=False,
        ),
    )
    _, h = p.wrap(width, 1000)
    p.drawOn(c, x, H - y - h)
    if h + y > limit + 0.2:
        print("Check", c.getPageNumber(), y + h, limit, text[:40])
    return y + h


def head(num, cat, title, lead):
    c.bookmarkPage("p" + str(num))
    c.addOutlineEntry(title, "p" + str(num))
    box(l, 29, 15, 4, teal)
    txt(l + 23, 34, "ATG   /   COLLATZ", 8.4, "B", teal)
    txt(r, 34, cat.upper(), 8.4, "B", muted, "right")
    rule(l, 46, r, 46)
    sz = 27
    while pdfmetrics.stringWidth(title, "SB", sz) > w:
        sz -= 0.3
    txt(l, 82, title, sz, "SB")
    para(96, lead, size=11.2, leading=16.2, color=muted, limit=148)
    rule(l, 751, r, 751)
    txt(l, 767, "INTEGER HISTORIES     /     SYNCHRONIZATION", 7.6, "B", muted)
    txt(r, 767, f"{num:02}    /    10", 8, "B", teal, "right")


def label(y, t):
    txt(l, y, t, 15.1, "SB", ink)


def note(y, h, t, body):
    box(l, y, w, h, ice)
    box(l, y, 3, h, teal)
    txt(l + 13, y + 19, t, 10.2, "B", teal)
    para(
        y + 26, body, x=l + 13, width=w - 26, size=10.05, leading=14.2, limit=y + h - 5
    )


def table(y, heads, rows, widths, height=21, size=9.2, hi=(), hsize=8.3):
    assert sum(widths) == w
    for i, items in enumerate([heads] + rows):
        bg = ink if i == 0 else ice if i in hi else pale if i % 2 else white
        box(l, y + i * height, w, height, bg)
        x = l
        for j, (k, t) in enumerate(zip(widths, items)):
            f = "B" if i == 0 or j == 0 or i in hi else "D"
            s = hsize if not i else size
            if pdfmetrics.stringWidth(str(t), f, s) > k - 10:
                print(
                    "Wide",
                    c.getPageNumber(),
                    t,
                    k,
                    pdfmetrics.stringWidth(str(t), f, s),
                )
            txt(
                x + (k - 7 if j else 7),
                y + (i + 0.5) * height + 0.34 * s,
                t,
                s,
                f,
                white if i == 0 else teal if i in hi else ink,
                "right" if j else "left",
            )
            x += k
    end = y + height * (len(rows) + 1)
    rule(l, end, r, end)
    return end


from functools import cache


@cache
def load(name):
    return list(read(OUT / (name + ".csv")))


def get(name, **kw):
    return [x for x in load(name) if all(x[k] == str(v) for k, v in kw.items())]


def one(name, **kw):
    rows = get(name, **kw)
    assert len(rows) == 1, (name, kw)
    return rows[0]


def f(t, n=4):
    return f"{float(t):.{n}f}"


def pct(x, n=2):
    return f"{100 * float(x):.{n}f}%"


def count(x):
    return f"{int(x):,}"


def end():
    c.showPage()


group = "within"


def course(tag):
    return get("boundary_windows", sample=group, rule=tag)


def cost(k):
    return one("boundary_summary", sample=group, rule=k)


def pos(k):
    return get("positions", sample=group, rule=k, window="all")


def recur(k, j="mean"):
    return one("path_recurrence", sample=group, rule=k, window=j)


def graph_pos(y0):
    rows = pos("P11")
    X = lambda i: 82 + i * 27.4
    Y = lambda p: y0 + 148 - float(p) * 272
    for v in [0, 0.1, 0.2, 0.3, 0.4, 0.5]:
        rule(73, Y(v), r, Y(v))
        txt(68, Y(v) + 3, pct(v, 0), 8.3, "D", muted, "right")
    for i, row in enumerate(rows):
        x = X(i)
        u = Y(row["observed"])
        box(x - 7, u, 14, Y(0) - u, teal if i in (0, 17) else "#ABC7CE")
        txt(x, Y(0) + 14, i + 1, 8.1, "D", muted, "center")
    rule(74, Y(rows[0]["fixed_local"]), 561, Y(rows[0]["fixed_local"]), navy, 1.4)
    for i, row in enumerate(rows):
        dot(X(i), Y(row["boundary"]), 2.6, red)
    txt(X(0) + 14, Y(rows[0]["observed"]) + 1, pct(rows[0]["observed"]), 9.3, "B", teal)
    txt(
        X(17) - 12,
        Y(rows[17]["observed"]) - 4,
        pct(rows[17]["observed"]),
        9.3,
        "B",
        teal,
        "right",
    )
    box(l, y0 + 179, 13, 9, teal)
    txt(l + 18, y0 + 187, "Observed agreement", 8.6, "D", muted)
    rule(218, y0 + 183, 236, y0 + 183, navy, 1.4)
    txt(243, y0 + 187, "Local counts only", 8.6, "D", muted)
    dot(398, y0 + 183, 2.6, red)
    txt(407, y0 + 187, "Counts and cut residues", 8.6, "D", muted)


head(
    1,
    "01   /   Results",
    "Where synchronized histories agree",
    "Matching integer residues shifts probability toward smaller losses in every window. The effect is concentrated in the first and last two-bit letters.",
)
label(155, "Match probability at each position in a 36-step window")
txt(
    l,
    172,
    "H pairs agreeing modulo 6 at all eight cuts, averaged over seven windows",
    9.3,
    "D",
    muted,
)
graph_pos(193)
para(
    397,
    "Among 135,542 pairs, the first letter matches 51.02% of the time, letters 2 through 16 average 25.99%, and the last matches 42.43%. The plot counts each pair once per window. Page 7 tests how well these boundary effects predict the whole distribution.",
    limit=455,
)
label(473, "Conditional cost when exactly one test is due")
rows = []
for k, mod in [("P10", "2"), ("P01", "3"), ("P11", "6"), ("P20", "4"), ("P02", "9")]:
    row = cost(k)
    rows.append(
        [
            mod,
            count(row["min_pairs"]),
            f(row["mean_one_due"], 5),
            f(row["fixed_local_weights"], 5),
            f(row["boundary_model"], 5),
        ]
    )
table(
    486,
    ["Modulus", "Same pairs", "Observed", "Local counts", "With residues"],
    rows,
    [73, 114, 98, 109, 126],
    20.5,
    9.1,
    [3],
)
para(
    621,
    "Each row requires agreement at all eight continuation cuts for the same pair. Costs are in bits, averaged equally across windows. The unrestricted mean for H was 1.93993 bits.",
    size=9.9,
    leading=14.2,
    limit=670,
)
note(
    674,
    62,
    "Scope of the experiment",
    "H contains retained histories with at least 142 odd inputs in the continuation. The main study uses 118,061 H histories. A further 81,920 were reserved for replication.",
)
end()

head(
    2,
    "02   /   Increasing restrictions",
    "How costs change as cuts accumulate",
    "Match odd counts in each half, then in the first k continuation windows. Once six window counts match, the seventh follows.",
)
label(159, "Seven tests on the same pair, measured jointly")
para(
    173,
    "For each surviving pair let z be its total number of matching letters. Out of C(126, 7) possible choices, C(z, 7) work, where C(n, r) denotes a binomial coefficient. The cost below is minus log₂ of the mean fraction that work, divided by seven.",
    limit=229,
)
rows = []
for j in range(7):

    def n(g, k):
        return one("nested", sample="old" if g == "G" else group, population=g, rule=k)

    a = n("G", "M1k" + str(j))
    b = n("H", "M1k" + str(j))
    rows.append(
        [
            j,
            count(a["pairs"]),
            f(a["final_bits_per_test"]),
            count(b["pairs"]),
            f(b["final_bits_per_test"]),
            f(b["segmented_weight_reference"]),
        ]
    )
table(
    240,
    ["k", "G pairs", "G bits", "H pairs", "H bits", "H model"],
    rows,
    [36, 120, 78, 109, 87, 90],
    21.2,
    9.3,
    [1],
)
para(
    422,
    "The model shuffles each row independently inside each segment, preserving the common segment weights. The unrestricted costs were 2.00000 bits per test in G and 1.94065 in H. Requiring equal total weights changes the mix of pairs. Each further cut also changes the within-segment bias.",
    size=10.15,
    leading=14.4,
    limit=489,
)
label(502, "Add exact congruences at the same cuts")
para(
    514,
    "Requiring equal residues modulo 6 at the original start, continuation entry, each interior cut used above and the terminal leaves 1,588,537 H pairs at k = 0, then 48,069, 1,450, 54 and 5. Joint costs at k = 0, 1 and 2 are 1.93086, 1.90639 and 1.87871 bits. No pairs reach k = 5. The modulus 36 leaves one pair by k = 2.",
    limit=591,
)
para(
    596,
    "For those three groups, one-test costs average 1.93020, 1.90641 and 1.88160 bits. Adding cross-sample pairs to the last row of the table raises the H count to 318.",
    size=9.9,
    leading=14.2,
    color=muted,
    limit=642,
)
note(
    651,
    85,
    "The strict weight comparison",
    "The 318 pairs share no histories. They cost 1.92685 bits per test versus 1.91256 from the fixed-segment model. The observed final count is 0.96 model standard deviations below its mean. This comparison imposes the weight tests alone.",
)
end()
head(
    3,
    "03   /   Simultaneous tests",
    "How stable is the price of a test?",
    "Hold the same 135,542 modulo 6 pairs fixed. Within each window, separate the seven choices by how many have already passed and how many are due now.",
)
label(158, "Conditional bits per test by number due")
para(
    171,
    "Each cell fixes the window, the number of earlier tests and the number due. The table averages costs equally over the feasible cells in each row. The first page instead combines earlier test counts before computing a cost for each window.",
    limit=229,
)
rows = []
for rec in get("by_due", rule="P11"):
    rows.append(
        [
            rec["due"],
            rec["cells"],
            f(rec["min"]),
            f(rec["max"]),
            f(rec["observed"]),
            f(rec["fixed_local"]),
            f(rec["boundary"]),
        ]
    )
table(
    234,
    ["Due", "Cells", "Low", "High", "Mean", "Counts only", "With residues"],
    rows,
    [44, 52, 70, 70, 66, 105, 113],
    21.1,
    9.15,
    [1, 7],
)
para(
    416,
    "Across all 154 cells, the largest absolute difference from the boundary prediction is 0.00831 bit per test. With either modulo 2 or modulo 3 alone, the largest difference is below 0.00071 bit. These are empirical ranges within this sample.",
    limit=480,
)
label(495, "A check using one forced letter")
para(
    507,
    "The effect is stronger modulo 4. The first letter must match. If the other 17 letters are independent and fair, a uniform set of a tests includes the first letter with probability a/18. The resulting chance of passing all a tests is 4<super>−a</super>(1 + a/6).",
    limit=572,
)
txt(306, 601, "Cost per test = 2 − log₂(1 + a/6) / a", 16.3, "D", teal, "center")
para(
    618,
    "The benefit of a single guaranteed match is spread over more tests as a increases. In H under modulo 4, the observed cell means rise from 1.732 to 1.789 bits.",
    size=10.1,
    leading=14.6,
    limit=661,
)
note(
    672,
    65,
    "What changes under stronger synchronization",
    "The per-test cost depends on the rule and on the number of tests due. The residue calculation captures most of the change across the tested rules.",
)
end()

head(
    4,
    "04   /   Boundary arithmetic",
    "Why the two edges differ",
    "The incoming binary residue specifies future parity bits. The outgoing ternary residue records information about past odd steps.",
)
label(160, "The incoming bit")
para(
    173,
    "Under T(x) = x/2 for even x and (3x + 1)/2 for odd x, equal states modulo 2 force the first parity to match. Agreement modulo 4 forces both bits in the first letter. With only the binary condition modulo 2 at every cut, the first letter matches 51.04% of the time and the final letter 26.04%.",
    limit=241,
)
label(262, "The outgoing trit")
para(
    274,
    "Immediately after an odd step the state is −1 modulo 3. Each subsequent halving changes its sign. With h trailing even steps the outgoing residue is (−1)<super>h+1</super> modulo 3. Matching residues fixes the parity of h across the pair. With only the ternary condition, the first letter matches 26.06% of the time and the last 42.53%.",
    limit=352,
)
label(368, "An exact comparison for independent fair bits")
para(
    381,
    "In a fair parity history extending indefinitely into the past, h has probability 2<super>−h−1</super>. Its parity is even with probability 2/3. Given equal outgoing residues, both runs are even with probability 4/5 and odd with probability 1/5.",
    limit=436,
)
table(
    446,
    ["Trailing run", "00", "01", "10", "11", "Match rate"],
    [
        ["Even", "1/4", "3/8", "0", "3/8", "11/32"],
        ["Odd", "1/4", "0", "3/4", "0", "5/8"],
    ],
    [145, 62, 62, 62, 62, 127],
    22,
    9.7,
)
para(
    525,
    "The match rate in a row is the sum of the four squared probabilities. The weighted average is 40%. At a letter k places back, only an all-even suffix of 2k steps transmits the constraint. Its probability is 4<super>−k</super>. Squaring the deviation from the uniform letter law gives the exact rate",
    limit=591,
)
txt(
    306,
    615,
    "P(match k letters from the end) = 1/4 + (3/20) · 16⁻ᵏ",
    16.1,
    "D",
    teal,
    "center",
)
note(
    646,
    89,
    "Why the H prediction differs",
    "The finite calculation keeps each row’s actual odd count and the exact boundary classes. It predicts 42.435% at the final letter under the combined condition. The fair-bit calculation explains how a constraint at the cut can affect earlier letters.",
)
end()
head(
    5,
    "05   /   Step probabilities",
    "How much mass lands on each step?",
    "In the last window, adjacent groups of integer counts create a gap from 4.011451… to 4.103429… bits. Synchronization changes the heights of the jumps on either side.",
)
label(158, "Individual jumps near four bits in H")
para(
    170,
    "In 3.95–4.13 bits, rows show steps with more than 0.01% of H’s live choices at entry. The H comparison keeps the total weight of each row. The three right columns use only pairs synchronized modulo 6, keeping the observed history up to the cut.",
    limit=227,
)
rows = []
for r1 in load("zoom"):
    rows.append(
        [f(r1["loss"], 6)]
        + [
            pct(r1[k], 4)
            for k in ("H", "fixed_total", "P11", "fixed_local", "boundary")
        ]
    )
table(
    233,
    ["Loss, bits", "All H", "Fixed total", "Mod 6", "Local counts", "With residues"],
    rows,
    [83, 76, 90, 79, 92, 100],
    19.5,
    8.85,
    [4, 10, 11],
)
para(
    520,
    "For example, the jump at 4.107276 bits carries 1.3315% in H. For synchronized pairs it carries 0.8124%. At the same incoming disagreements, the two local models give 1.0040% and 0.8116%.",
    limit=578,
)
label(597, "What repeats across independent draws?")
para(
    607,
    "Across the 4.10–4.12 bit band, H assigns 3.91303% versus 3.91117% expected. The gap is 0.00186 percentage point with an estimated standard error of 0.00152. In the two larger samples the differences have opposite signs.",
    limit=667,
)
note(
    676,
    60,
    "Full distribution",
    "H_steps.csv gives all 6,910 window and step combinations. It uses the full prediction on page 7. The table above fixes the observed past for the synchronized pairs.",
)
end()

head(
    6,
    "06   /   Persistence",
    "The same shift occurs in every window",
    "The same mismatch count can give a different loss in each window. Tracking counts lets us compare the steps as their locations change.",
)
label(159, "At least six matches among 18 letters")
txt(
    l,
    178,
    "Entry-weighted probability on the same 135,542 pairs synchronized modulo 6",
    9.3,
    "D",
    muted,
)
rs = get("path_recurrence", sample=group, rule="P11")[:7]
X = lambda i: 96 + 73 * i
Y = lambda v: 359 - (float(v) - 0.30) * 1250
for v in [0.30, 0.33, 0.36, 0.39, 0.42]:
    rule(72, Y(v), r, Y(v))
    txt(66, Y(v) + 3, pct(v, 0), 8.8, "D", muted, "right")
for field, color in [("fixed_hit", navy), ("hit", teal), ("boundary_hit", red)]:
    for i in range(6):
        rule(
            X(i),
            Y(rs[i][field]),
            X(i + 1),
            Y(rs[i + 1][field]),
            color,
            1.25 if color != teal else 2.8,
        )
    for i, v in enumerate(rs):
        dot(X(i), Y(v[field]), 4.2 if field == "hit" else 2.6, color)
for i in range(7):
    txt(X(i), 375, i + 1, 9, "B", muted, "center")
for x, k, color in [
    (53, "Observed", teal),
    (213, "Local counts", navy),
    (383, "With cut residues", red),
]:
    dot(x, 396, 3, color)
    txt(x + 10, 399, k, 9.1, "D", ink)
label(433, "Where the probability moves")
rows = []
for d in [11, 12, 13, 14, 15, 16]:
    vals = get("boundary_misses", rule="P11", d=d)
    avg = lambda k: sum(float(r[k]) for r in vals) / 7
    rows.append(
        [
            str(d),
            *[pct(avg(k), 3) for k in ("observed", "fixed_local", "boundary")],
            str(sum(float(v["observed"]) > float(v["fixed_local"]) for v in vals))
            + " of 7",
        ]
    )
table(
    447,
    ["Misses", "Observed", "Local counts", "With residues", "Above local¹"],
    rows,
    [74, 98, 112, 114, 122],
    21,
    9.35,
    [2, 5],
)
para(
    607,
    "¹ Number of windows above the fixed local weight prediction. The average uses equal weight per window. Row probabilities cover the listed mismatch counts only.",
    size=9.7,
    leading=14.2,
    color=muted,
    limit=652,
)
note(
    658,
    77,
    "A direct consecutive-window test",
    "With six or more matches in the current window, the next window also reached six 40.23% of the time. Keeping local weights predicted 32.10%. Including the two boundary conditions predicted 40.06%.",
)
end()

head(
    7,
    "07   /   Full path",
    "Can the model predict all seven windows?",
    "For each pair keep both sets of window weights. Start with zero disagreements and add each predicted count to the predicted past.",
)
label(160, "Largest gap in cumulative step probability")
para(
    173,
    "For each loss threshold, compare the shares at or below that threshold. The table gives the largest absolute gap over all thresholds, in percentage points. Both models predict the past. Only the second uses each incoming bit and outgoing trit.",
    limit=234,
)
rows = []
for j in range(1, 8):
    both = [one("full_distances", sample=q, window=j) for q in ("within", "F")]
    rows.append(
        [
            j,
            *[
                f(100 * float(x[k]), 3)
                for x in both
                for k in ("CDF_weights", "CDF_residues")
            ],
        ]
    )
table(
    240,
    ["Window", "A–E weights", "A–E + residues", "F weights", "F + residues"],
    rows,
    [72, 111, 122, 97, 118],
    21.4,
    9.4,
    [1, 7],
)
para(
    429,
    "The discrepancy from window weights grows with each cut in both samples. With residues, the largest cumulative gap stays below 0.29 percentage point in every window. The comparison uses the entire distribution, including the steps near four bits.",
    limit=491,
)
label(509, "All seven tests, one selection")
rows = []
for q, t in [("within", "A–E"), ("F", "F")]:
    rec = one("full_path", sample=q, metric="terminal_per_test")
    rows.append(
        [t, *[f(rec[x], 6) for x in ("observed", "weights", "residues", "gap", "se")]]
    )
table(
    523,
    ["Sample", "Observed", "Weights", "+ residues", "Gap", "SE of gap"],
    rows,
    [66, 93, 94, 95, 85, 87],
    22,
    9.1,
)
para(
    604,
    "Costs are joint bits per test. The gap subtracts the prediction with residues. The corrected gaps have opposite signs and each is smaller than one standard error.",
    size=10.1,
    leading=14.6,
    limit=655,
)
note(
    659,
    78,
    "One step near four bits",
    "At 4.107276 bits, the main sample gives 0.8124% against 1.3187% using weights and 0.8008% with residues. F gives 0.7975% against 1.3196% and 0.7995%. This analysis was added after examining F.",
)
end()

head(
    8,
    "08   /   Replication",
    "Which residuals survive a fresh test?",
    "The original samples A–C and the two larger samples D–E suggested two possible residuals. A separate sample F was reserved to evaluate them on new integer starts.",
)
label(162, "First check on individual loss steps")
para(
    175,
    "In each window, I selected the largest absolute standardized difference in A–C among steps with model mass at least 0.1%. The same steps gave smaller standardized differences in D–E in six windows. None reached two batch standard errors in the pooled D–E data.",
    limit=239,
)
rs = get("held_out", sample="old")
vals = []
for v in rs:
    q = one("held_out", sample="fresh", window=v["window"])
    vals.append(
        [v["window"], f(v["loss"], 5), f(v["standardized"], 2), f(q["standardized"], 2)]
    )
table(
    245,
    ["Window", "Selected loss", "A–C difference / SE", "D–E difference / SE"],
    vals,
    [86, 113, 157, 164],
    18.7,
    9,
    [7],
)
label(425, "Two tests fixed before evaluating F")
para(
    438,
    "<b>Primary.</b> On the modulo 6 pairs, subtract the boundary prediction from each indicator of at least six matches. Multiply each residual by the next one on the same pair. The mean was positive in all five samples. The pooled estimate was +0.000685 with standard error 0.000351. Independent local arrangements predict zero.",
    limit=514,
)
para(
    520,
    "<b>Secondary.</b> Across 59 comparisons with reference share at least 0.1%, the largest standardized residual was for exactly three matches under the modulo 2 condition. The observed share was below the corrected prediction in all seven windows, by 0.01346 percentage point on average.",
    limit=592,
)
if (OUT / "holdout.csv").exists():
    A1 = one("holdout", test="mod6_product", window="mean")
    A2 = one("holdout", test="mod2_d15", window="mean")
    rows = []
    for label1, record in [("Product, mod 6", A1), ("Three matches, mod 2", A2)]:
        rows.append(
            [
                label1,
                count(record["pairs"]),
                f"{float(record['gap']):+.7f}",
                f(record["se"], 7),
                f(float(record["gap"]) / float(record["se"]), 2),
            ]
        )
    table(
        598,
        ["Fresh F test", "Pairs", "Difference", "SE", "Diff. / SE"],
        rows,
        [159, 100, 104, 89, 68],
        22,
        9.25,
    )
    note(
        675,
        61,
        "Reading the replication",
        "The product stayed positive. The three-match gap changed sign. Both differences, in probability units, are smaller than one batch standard error.",
    )
else:
    txt(l, 620, "Pending independent replication", 10)
end()

head(
    9,
    "09   /   Counting method",
    "How each probability was computed",
    "Group 252 parities into 126 two-bit letters. For each pair of histories, choose seven positions once across all seven windows of 18 letters.",
)
label(162, "A step measures loss for one pair")
para(
    173,
    "If f earlier letters disagree, K = 126 − f positions remain available. If d more disagree in the present window, the live count falls from C(K, 7) to C(K − d, 7). Its loss is the log₂ ratio. Zero survivors give infinite loss. Sum the incoming counts for each distinct rational ratio and divide by the total incoming count.",
    limit=242,
)
label(260, "The conditional test cost")
para(
    273,
    "Suppose a of the seven choices fall in this window. Each pair contributes C(K − 18, 7 − a) times C(18, a) at entry and the same first factor times C(18 − d, a) at exit. Sum over pairs and divide the log₂ entry-to-exit ratio by a. This keeps all previous choices alive. For a = 1, it measures the cost when one selected letter must match now.",
    limit=363,
)
label(371, "Three reference calculations")
para(
    384,
    "<b>Fixed total.</b> Independently permute each row’s 252 bits at its observed odd count. The overlap of two sets of odd positions has a hypergeometric distribution. Given the number of differing bits, their locations are uniform. Counting the ways those bits occupy letters yields every loss probability without simulating shuffles.",
    limit=454,
)
para(
    463,
    "<b>Local counts.</b> Keep the actual prefix and the two observed odd counts for the current window. Rearrange its 36 bits separately within each row. In the consecutive-window comparison, keep both observed window counts on each history.",
    limit=522,
)
para(
    531,
    "<b>Local counts and residues.</b> Further restrict each row to its actual initial parity bits and outgoing trits. A dynamic program counts both words jointly by weight, residue and mismatches. It uses the two exact affine branches modulo 3 or 9. This predicts the forced effect of the congruence test.",
    limit=613,
)
note(
    630,
    105,
    "An important conditioning distinction",
    "The local models use the observed earlier disagreements. The fixed-total model and the two models on page 7 predict the distribution of earlier disagreements as well. The rearranged words need not generate the original positive integer starts.",
)
end()
head(
    10,
    "10   /   Scope and checks",
    "Populations, replication and limits",
    "The data use integer starts in [2¹²⁶, 2¹²⁷). Every start runs for 504 shortcut steps. The same pair is retained throughout a test, including its exact final integers.",
)
label(158, "Population definitions")
para(
    171,
    "Let Wᵢ count odd inputs in the first i steps and put sᵢ = Wᵢ log₂ 3 − i. The eligible population has sᵢ ≥ 0 through time 252 and W₂₅₂ ≤ 176. G additionally requires sᵢ ≥ −93.24 from time 252 through 504. H consists of G rows with at least 142 odd inputs during the continuation.",
    limit=247,
)
table(
    246,
    ["Sample", "G starts used", "H starts used", "Purpose"],
    [
        ["A–C", "786,231", "19,757", "Initial comparisons"],
        ["D–E", "—", "98,304", "Larger H samples"],
        ["F", "—", "81,920", "Independent tests on page 8"],
    ],
    [81, 109, 111, 219],
    21,
    9.2,
)
para(
    345,
    "The starting generator draws uniform ranks in the admissible 126-bit parity tree, fixes the shell’s high bit and rejects draws failing the remaining requirements. D–F continue until a specified number of H starts has been obtained. All H histories were checked again using individual shortcut steps and unbounded integer arithmetic.",
    limit=427,
)
label(443, "Dependence and sampling error")
para(
    456,
    "The main H analysis uses 2,480,937,899 within-sample pairs. The unrestricted G comparison uses 1,609,396,518 within-batch pairs. Global cut tests use all pairs satisfying their conditions within each sample. The 318-pair comparison explicitly includes cross-sample pairs. The two populations overlap.",
    limit=527,
)
para(
    533,
    "The standard errors (SE) use 64 batch deletions. Each deletion removes all pairs touching any deleted row. The fixed-total model is recomputed on the remaining weight distribution. The estimates are descriptive, especially for rare counts and after scanning many outcomes.",
    limit=606,
)
note(
    621,
    115,
    "What remains open",
    "The project’s asymptotic test includes equal cumulative weights and congruences modulo 6<super>48</super> at this m. All 966,455 retained starts, including F, had distinct residues at time zero. The smaller moduli here expose how the boundaries affect survival. A proof still needs a uniform estimate for the joint population passing every required cut and the terminal restrictions as m grows.",
)
end()
c.save()
print(out)
