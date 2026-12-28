"""Carry moments by observable quotient trits on one genuine reduced key."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
import sys

from matched_carries import catalog, line, times, reading
from partner_witness import CASE
from quotient_faces import bins

# Bit zero of the mask reveals the low trit of z, bit one the high trit.
EXPONENTS = (1, 2, 4, 8, 16)
HEADER = ('withheld', 'mask', 'opposite', 'p1', 'p2', 'p4', 'p8', 'p16',
          'limit', 'minority_exact')
SCALE = 10**12
GUARD = 10**14


def bases(row, labels, side):
    # Auxiliary index to make (terminal cell, index, z) identify a face.
    # Count all 21 heads, including those absent here.
    ties = Counter()
    groups = [defaultdict(Counter) for _ in range(4)]
    eligible = sorted((i, mask) for i, mask in row.items() if side*i > 0)
    for f, z in enumerate(labels):
        index = ties[f % 900, z]
        ties[f % 900, z] += 1
        options = tuple(i for i, mask in eligible if (mask >> f) & 1)
        if options:
            for group, known in zip(groups, (0, z % 3, z // 3, z)):
                group[f % 900, index, known][options] += 1
    for mask, group in enumerate(groups):
        for pattern, mult in Counter(tuple(sorted(x.items())) for x in group.values()).items():
            totals = Counter()
            for options, cnt in pattern:
                for i in options:
                    totals[i] += F(cnt, row[i].bit_count())
            yield mask, mult, totals


def references(paths, j, cut, sign):
    cells = defaultdict(Counter)
    for p in paths.values():
        cells[p[:cut]][p[j]] += 1
    for c in range(3):
        rates = Counter()
        for counts in cells.values():
            size = sum(counts.values())
            rates[F(counts[0, (c+sign) % 3]+counts[sign, c], size)] += size
        yield [sum(n*q**t for q, n in rates.items()) for t in EXPONENTS]+[rates[1]]


def contribution(totals, past, paths, j, cut, ref):
    # Masses include the chance of reaching the detailed past.
    nodes = defaultdict(Counter)
    for label, mass in totals.items():
        nodes[past[label][:j]][paths[label][j]] += mass
    splits, minority = defaultdict(Counter), defaultdict(Counter)
    for u, cells in nodes.items():
        if len(cells) == 1:
            continue
        left, right = cells.values()
        c, = {(d-o) % 3 for o, d in cells}
        splits[u[:cut]][c] += left*right/(left+right)
        minority[u[:cut]][c] += min(left, right)
    for v, mass in splits.items():
        den = sum(mass.values())
        for c, w in mass.items():
            score = [w*(w/den)**t*q for t, q in zip(EXPONENTS, ref[c])]
            exact = ref[c][-1] if w == den else 0
            yield [w*len(paths), *score, w*exact, minority[v][c]*exact]


def run():
    words, graph = line(CASE, catalog())
    labels = bins(CASE[0])
    row = graph[0]
    assert len(row) == 50
    paths = {u: tuple((o, d) for _, o, d in reading(
        words[0][0], words[u][0], 1 if u > 0 else -1, abs(u)))[:12] for u in row}
    past = {u: tuple(times(w[0])) for u, w in words.items()}
    price = F(1, 12*len(row)**2)
    sums, counts = defaultdict(Counter), Counter()
    for side in (-1, 1):
        groups = list(bases(row, labels, side))
        for length, j in product((1, 2, 4), range(12)):
            cut = max(0, j+1-length)
            sign = side*(-1)**past[0][j] % 3
            ref = list(references(paths, j, cut, sign))
            for mask, mult, options in groups:
                for values in contribution(options, past, paths, j, cut, ref):
                    key = length, mask
                    counts[key] += 1
                    for i, x in enumerate(values):
                        sums[key][i] += int(x*price*mult*SCALE*GUARD)
    for key, row in sorted(sums.items()):
        lo = tuple(round(F(row[i], GUARD)) for i in range(8))
        hi = tuple(round(F(row[i]+counts[key], GUARD)) for i in range(8))
        assert lo == hi and all(a >= b for a, b in zip(lo[:6], lo[1:7]))
        yield (*key, *lo)


if __name__ == '__main__':
    stream = csv.writer(sys.stdout, lineterminator='\n')
    stream.writerow(HEADER)
    stream.writerows(run())
