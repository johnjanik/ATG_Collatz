"""Two likelihood ratios on the SAME terminal bin, under two sampling laws."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from itertools import product
from math import lcm
import sys

from matched_carries import LINES, catalog, line, reading, times
from partner_witness import CASE
from quotient_faces import bins

LENGTHS = (1, 2, 4, 8, 12)
DEN = (2, 4, 8, 64, 1024, 0)  # zero is the right limit at zero
HEADER = ('line', 'withheld', 'inverse', 'reach', 'within', 'separate_only',
          'original', 'posterior', 'paired', 'exception')
SCALE = 10**12
UNIT = 10**32


def pool_types(row, base):
    """How many literal faces give each same-side pool?"""
    out = Counter()
    for sign in (-1, 1):
        groups = {(): (1 << 18900)-1}
        for i, mask in row.items():
            if sign*(i-base) <= 0:
                continue
            nxt = {}
            for pool, current in groups.items():
                if current & mask:
                    nxt[pool+(i,)] = current & mask
                if current & ~mask:
                    nxt[pool] = current & ~mask
            groups = nxt
        for pool, mask in groups.items():
            if len(pool) >= 2:
                out[sign, pool] += mask.bit_count()
    return out


def raw_splits(types, cells, past, j, base, weights, common):
    # Store ordered opposite weights as integer lower bounds with absolute
    # error at most one unit per detailed past before the face multiplier.
    for (side, pool), mult in types.items():
        nodes = defaultdict(Counter)
        for i in pool:
            nodes[past[i][:j]][cells[i][j]] += weights[i]
        sign = side*(-1)**past[base][j] % 3
        data = []
        for u, pair in nodes.items():
            if len(pair) == 1:
                continue
            c, = {(d-o) % 3 for o, d in pair}
            left, right = pair[0, c], pair[sign, (c+sign) % 3]
            assert left*right and len(pair) == 2
            data.append((u, c, UNIT*left*right//(common*(left+right))))
        if data:
            yield sign, mult, data


def active(raw, cut):
    out = Counter()
    for s, mult, data in raw:
        merged = defaultdict(Counter)
        for u, c, w in data:
            merged[u[:cut]][c] += w
        for mass in merged.values():
            total = sum(mass.values())
            for c, w in mass.items():
                for n in DEN:
                    extra = max(0, w-n*(total-w)) if n else w*(len(mass) == 1)
                    out[s, c, n] += mult*extra
    return out


def misses(cell, s, c):
    return cell not in ((0, (c+s) % 3), (s, c))


def stats(groups, totals, cells, j, mult, d, score, target, length):
    t = len(cells)
    for s, c in product((1, 2), range(3)):
        f = [0]*9
        for i in cells:
            if misses(cells[i][j], s, c):
                for z, val in enumerate(mult[i]):
                    f[z] += val
        nf = sum(f)
        if not nf:
            continue
        assert nf % d == 0
        for ids in groups.values():
            u = len(ids)
            hit = [0]*9
            bad = [0]*9
            for i in ids:
                missed = misses(cells[i][j], s, c)
                for z, val in enumerate(mult[i]):
                    hit[z] += val
                    if missed:
                        bad[z] += val
            for n in DEN:
                first = second = both = post = 0
                for z, count in enumerate(f):
                    if not count or not hit[z]:
                        continue
                    a = not n or n*t*hit[z] >= u*totals[z]
                    b = (n*bad[z]*totals[z] >= hit[z]*count) if n else bad[z] > 0
                    first += a*count
                    second += b*count
                    if a and b:
                        both += count
                        if not n or n*count >= totals[z]:
                            post += hit[z]
                low1, low2, low, small = (n*first < nf, n*second < nf,
                                          n*both < nf, n*post < d*u) if n else (
                                              not first, not second, not both, not post)
                exceptional = n and small and n*sum(bad) >= 4*d*u
                values = (low1, low2, low and not (low1 or low2), low, small)
                for k, x in enumerate(values):
                    if x:
                        target[length, n, k] += u*(nf//d)
                if small:
                    target[length, n, 5] += u*score[s, c, n]
                if exceptional:
                    target[length, n, 6] += u*(nf//d)


def run(example, index):
    words, graph = line(example, catalog())
    faces = bins(example[0])
    masks = [sum(1 << i for i, v in enumerate(faces) if v == z) for z in range(9)]
    pivot = example[2].index(1)
    past = {i: tuple(times(row[pivot])) for i, row in words.items()}
    n = sum(map(len, graph.values()))
    results = Counter()
    for base, row in graph.items():
        t = len(row)
        d = lcm(*(mask.bit_count() for mask in row.values()))
        price = {i: d//mask.bit_count() for i, mask in row.items()}
        weights = {i: tuple((mask & mz).bit_count()*price[i] for mz in masks)
                   for i, mask in row.items()}
        totals = [sum(col) for col in zip(*weights.values())]
        assert sum(totals) == t*d
        cells = {i: tuple((o, q) for _, o, q in reading(
            words[base][pivot], words[i][pivot], 1 if i > base else -1, abs(i-base)))[:12]
                 for i in row}
        pools = pool_types(row, base)
        acc = Counter()
        for j in range(12):
            raw = list(raw_splits(pools, cells, past, j, base, price, d))
            for length in LENGTHS:
                cut = max(0, j+1-length)
                groups = defaultdict(list)
                for i, path in cells.items():
                    groups[path[:cut]].append(i)
                stats(groups, totals, cells, j, weights, d, active(raw, cut), acc, length)
        for key, value in acc.items():
            results[key] += F(value, t*(UNIT if key[-1] == 5 else 4))
    assert n < 4000 and len(graph) < 100 and max(map(len, graph.values())) <= 100
    for length, inv in product(LENGTHS, DEN):
        exact = [results[length, inv, k]*SCALE/(12*n) for k in range(7)]
        nums = tuple(round(x) for x in exact)
        # Less than 10^-8 of a trillionth even after accumulation. The
        # conservative two-sided error also covers cancellations at price n.
        assert nums[5] == round(exact[5]+F(1, 10**8)) == round(exact[5]-F(1, 10**8))
        yield (index, length, inv, *nums)


if __name__ == '__main__':
    stream = csv.writer(sys.stdout, lineterminator='\n')
    stream.writerow(HEADER)
    for i, case in enumerate(LINES+(CASE,), 1):
        stream.writerows(run(case, i))
