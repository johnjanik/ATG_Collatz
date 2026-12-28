"""Test which disclosed trits preserve the comparison of carries at an exact bin."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from itertools import product
from math import lcm
import sys

from matched_carries import catalog, line, times, reading
from partner_witness import CASE
from quotient_faces import bins

PRICES = (1, 2, 4, 8, 16)
SCALE = 10**12
GUARD = 10**13
HEADER = ('withheld', 'mask', 'price', 'exact', 'visible', 'hidden')


def patterns(row, labels, side):
    # A pool survives only as a whole. Retain the multiset of true pools in
    # a disclosure class, so that no two labels are paired across bins.
    ties = Counter()
    groups = [defaultdict(list) for _ in range(4)]
    for f, z in enumerate(labels):
        key = f % 900, ties[f % 900, z]
        ties[f % 900, z] += 1
        pool = tuple(i for i, m in row.items() if side*i > 0 and (m >> f) & 1)
        if pool:
            for group, value in zip(groups, (0, z % 3, z // 3, z)):
                group[key, value].append(pool)
    return [Counter(tuple(sorted(v)) for v in group.values()) for group in groups]


def by_node(pool, weights, past, cells, j, cut):
    detailed = defaultdict(Counter)
    for i in pool:
        o, d = cells[i][j]
        detailed[past[i][:j], (d-o) % 3][bool(o)] += weights[i]
    d = defaultdict(Counter)
    for (u, c), w in detailed.items():
        if len(w) == 2:
            d[u[:cut]][c] += F(w[True]*w[False], sum(w.values()))
    return d


def verify_rounding(total, n):
    lo, hi = round(F(total, GUARD)), round(F(total+n, GUARD))
    assert lo == hi
    return lo


def run():
    words, graph = line(CASE, catalog())
    row = graph[0]
    faces = bins(CASE[0])
    denom = lcm(*(m.bit_count() for m in row.values()))
    weights = {i: denom//m.bit_count() for i, m in row.items()}
    past = {i: tuple(times(w[0])) for i, w in words.items()}
    cells = {i: tuple((o, d) for _, o, d in reading(
        words[0][0], words[i][0], 1 if i > 0 else -1, abs(i)))[:12] for i in row}
    scale = F(SCALE*GUARD, 12*len(row)**2*denom)
    accum, counts = Counter(), Counter()
    for side in (-1, 1):
        groups = patterns(row, faces, side)
        for length, j in product((1, 2, 4), range(12)):
            cut = max(0, j+1-length)
            split = {p: by_node(p, weights, past, cells, j, cut) for p, in groups[3]}
            sign = side*(-1)**past[0][j] % 3
            ref = defaultdict(Counter)
            for path in cells.values():
                ref[path[:cut]][path[j]] += 1
            probs = [Counter() for _ in range(3)]
            for freq in ref.values():
                n = sum(freq.values())
                for c in range(3):
                    probs[c][F(freq[0, (c+sign) % 3]+freq[sign, c], n)] += n
            for mask, patterns0 in enumerate(groups):
                for pools, mult in patterns0.items():
                    merged = defaultdict(Counter)
                    for p in pools:
                        for v, mass in split[p].items():
                            merged[v].update(mass)
                    for mass in merged.values():
                        total = sum(mass.values())
                        for c, active in mass.items():
                            for hit, n in probs[c].items():
                                leakage = total-active*hit
                                for price in PRICES:
                                    value = active-price*leakage
                                    if value <= 0:
                                        break
                                    key = length, mask, price
                                    accum[key] += int(value*mult*n*scale)
                                    counts[key] += 1
    for length, mask, price in product((1, 2, 4), range(4), PRICES):
        k = length, mask, price
        f = length, 3, price
        exact = verify_rounding(accum[f], counts[f])
        visible = verify_rounding(accum[k], counts[k])
        # The difference can include one unit of rounding if taken AFTER display.
        hidden = verify_rounding(accum[f]-accum[k]-counts[k], counts[k]+counts[f])
        assert hidden >= 0
        yield (*k, exact, visible, hidden)


if __name__ == '__main__':
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(HEADER)
    writer.writerows(run())
