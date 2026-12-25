"""Count the simultaneous integer restrictions in nine disjoint windows.

These are tests on differences, not counts of actual Collatz endpoints.
"""

import csv
import sys
from collections import Counter
from math import prod

LENGTHS = range(120, 421, 20)


def minimum_weight(m):
    k = 0
    while 3**k < 1 << m:
        k += 1
    return k


def problem(m):
    k = minimum_weight(m)
    h = (m**m // (k**k * (m - k) ** (m - k))).bit_length() - 1
    d = 3**k
    V = (d + k * d // (3 << m)) >> h
    J = V.bit_length() - 1
    assert 1000 * k <= 636 * m
    return k, h, J


def choices(m, k, h, J, i):
    # M_i = 2^end 3^(k-W). Divide both the distance and A=2^(m+h)
    # by the binary factor of M_i, then iterate the rotation modulo 3^(k-W).
    start = i * m // 9
    w = minimum_weight(start)
    left = (3**w - 1).bit_length()
    end = left + (8 * J * (i + 1)) // 9 - (8 * J * i) // 9
    assert start <= left < end <= (i + 1) * m // 9
    mod = 3 ** (k - w)
    radius = 3**k >> end
    step = pow(2, m + h - end, mod)
    z = 0
    out = [0]
    for v in range(1, 1 << J):
        z += step
        if z >= mod:
            z -= mod
        if z <= radius or z >= mod - radius:
            out.extend([v, -v])
    return out


def sums(sets):
    counts = {0: 1}
    for S in sets:
        result = Counter()
        for a, n in counts.items():
            for b in S:
                result[a + b] += n
        counts = result
    return counts


def closed(sets):
    # Split on cardinality to balance the two sides.
    parts = [[], []]
    sizes = [1, 1]
    for S in sorted(sets, key=len, reverse=True):
        i = int(sizes[0] > sizes[1])
        parts[i].append(S)
        sizes[i] *= len(S)
    first, second = map(sums, parts)
    return sum(n * second.get(-a, 0) for a, n in first.items())


def row(m):
    k, h, J = problem(m)
    sets = [choices(m, k, h, J, i) for i in range(9)]
    sizes = list(map(len, sets))
    return m, k, h, J, *sizes, prod(sizes[:-1]), closed(sets)


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["m", "k", "h", "J", *(f"edge{i}" for i in range(9)), "tree", "cycle"])
    for m in LENGTHS:
        out.writerow(row(m))
