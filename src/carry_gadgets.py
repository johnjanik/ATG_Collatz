"""Terminal comparison using two genuine shortcut parity patterns."""

import csv
from collections import defaultdict
from functools import cache
from itertools import groupby
import sys

HEADER = ("length", "weight", "depth", "ternary", "blocks", "end_weight",
          "rotation_groups", "largest", "base", "partners", "full_bins",
          "passing_bin", "cancel_then_carry", "probability_ppb", "cumulative_ppb")


@cache
def ceil_weight(m):
    j = 0
    while 3**j < 2**m:
        j += 1
    return j


def parameters(m):
    k = ceil_weight(m)
    h = (m**m//(k**k * (m-k)**(m-k))).bit_length()-1
    d = 3**k
    v = (d + k*d//(3*2**m)) >> h
    g, length = 1, 0
    while 3*g <= 2*v+1:
        g *= 3
        length += 1
    return k, h, length


@cache
def common(start):
    out = []
    odd = 0
    for i in range(start):
        bit = int(3**max(odd-2, 0) < 2**(i+1))
        out.append(bit)
        odd += bit
    assert odd == ceil_weight(start)+2
    return tuple(out)


def word(m, n, index, ending):
    start = m-16-10*n
    weights = [ceil_weight(i)+2 for i in range(start, m-15, 10)]
    out = list(common(start))
    for j, (x, y) in enumerate(zip(weights, weights[1:])):
        w = y-x
        out.extend([0]*(8-w)+[1]*(w-3))
        out.extend([1, 0, 1, 0, 1] if index >> (n-j-1) & 1 else [1, 1, 1, 0, 0])
    w = ceil_weight(m)-weights[-1]
    out.extend([1]*(w-1)+[0]*ending+[1]+[0]*(16-w-ending))
    assert len(out) == m and w in (8, 9)
    return out


def labels(m, n):
    k, h, length = parameters(m)
    assert length > 9+7*n
    inv = pow(2**(m+h), -1, 3**k)
    bins = {}
    for x in range(1 << n):
        row = []
        for ending in range(3):
            v = 0
            for t, odd in enumerate(word(m, n, x, ending)):
                if odd:
                    v = 3*v+(1 << t)
            row.append(divmod(v*inv % 3**k, 3**length))
        bins[x] = row
    return bins


def rows():
    from fractions import Fraction as F
    for n in range(2, 10):
        m = 1000+235*n
        k, h, length = parameters(m)
        w = k-ceil_weight(m-16)-2
        table = labels(m, n)
        groups = defaultdict(list)
        for x, row in table.items():
            groups[tuple(sorted(range(3), key=lambda e: row[e][1]))].append(x)
        perm, indices = min(groups.items(), key=lambda pair: (-len(pair[1]), pair[0]))
        indices.sort(key=lambda i: table[i][perm[0]][1])
        base = indices[0]
        count = len(indices)-1
        hits = sum(len({b for i in (base, x) for b, _ in table[i]}) == 1
                   for x in indices[1:])
        # First different block. Bit zero indexes the last varying block.
        entered, cumulative, cancels = count**2, F(0), 0
        for j in range(n):
            current = sum(len(list(group))**2 for _, group in
                          groupby(sorted(i % 2**(j+1) for i in indices[1:])))
            cumulative += 1-F(current, entered)
            cancels += entered-current
            entered = current
        assert entered == count
        yield (m, k, h, length, n, w, len(groups), count+1, base, count,
               len({b for row in table.values() for b, _ in row}), hits, cancels,
               round(F(10**9, count)), round(cumulative*10**9))


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows())
