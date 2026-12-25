"""Signed and absolute products over ordered distinct lifts before relation tests."""

import csv
import sys
from collections import Counter, defaultdict
from math import comb, factorial

from shared_digits import words

CASES = {
    (12, 8, 5): [0, 3, 5, 7],
    (14, 9, 6): [0, 4, 6, 8],
    (15, 10, 7): [0, 4, 7, 9],
    (19, 12, 15): [0, 5, 9, 11],
}


def coefficients(weights):
    # Coefficients of prod (1 + w*t), up to degree nine.
    p = [1] + [0] * 9
    for w in weights:
        for j in range(9, 0, -1):
            p[j] += w * p[j - 1]
    return p


def update(p, old, change):
    # Synthetic division by 1 + old*t, then replace old by old+change.
    v = 0
    for j in range(10):
        orig = p[j]
        p[j] += v * change
        v = orig - v * old


def centered(m, k, h, i):
    q, d = 1 << m, 3**k
    n = ((3 + k) * d // 3).bit_length()
    M = 1 << (n - i)
    V = (d + k * d // (3 * q)) >> h
    groups = defaultdict(list)
    for x, c in words(m, k):
        for v in range(-V, V + 1):
            groups[(c - ((q << h) * v % d)) % (1 << n)].append(v)
    prefixes = defaultdict(list)
    for diff, vs in groups.items():
        prefixes[diff % (1 << i)].append(vs)
    hits = signed = absolute = 0
    for lists in prefixes.values():
        counts = Counter(v for row in lists for v in row)
        pos = coefficients(counts.values())
        neg = [x * (-1) ** j for j, x in enumerate(pos)]
        # Empty high-digit classes use the unchanged polynomial.
        signed += (M - len(lists)) * neg[9]
        absolute += (M - len(lists)) * pos[9]
        for vs in lists:
            hits += comb(len(vs), 9)
            a, b = pos[:], neg[:]
            for v in vs:
                update(a, counts[v], M - 2 * counts[v])
                update(b, -counts[v], M)
            signed += b[9]
            absolute += a[9]
    return (
        m,
        k,
        h,
        i,
        n,
        hits * factorial(9),
        signed * factorial(9),
        absolute * factorial(9),
    )


if __name__ == "__main__":
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(
        [
            "m",
            "k",
            "h",
            "i",
            "n",
            "ordered_distinct",
            "signed_numerator",
            "absolute_numerator",
        ]
    )
    for params, cuts in CASES.items():
        for i in cuts:
            w.writerow(centered(*params, i))
