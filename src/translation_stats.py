"""Classify exact common translations in the original reduced-depth profiles."""

import csv
import sys
from collections import Counter, defaultdict
from itertools import combinations, pairwise
from math import perm

from check_reading import smooth_part
from compatible_middle import constant
from scattered_bins import groups

CASES = [(19, 12, 6), (20, 13, 7), (21, 14, 8), (22, 14, 10)]
HEADER = (
    "m",
    "k",
    "h",
    "G",
    "R",
    "range",
    "triples",
    "peak",
    "pairs",
    "same_two",
    "same_four",
    "all_two_change",
    "all_four_change",
)


def code(w, m, r):
    """Sums over groups of r gaps (including a short last group), then zeros."""
    ones = [-1] + [i for i in range(m) if w >> i & 1]
    gaps = [b - a for a, b in pairwise(ones)]
    return tuple(sum(gaps[i : i + r]) for i in range(0, len(gaps), r)) + (
        m - 1 - ones[-1],
    )


def region(t, m):
    s = smooth_part(t)
    if s**100 < 2 ** (29 * m):
        return 0
    if s**20 < 2 ** (9 * m):
        return 1
    return 2


def matches(m, k, h, classes, g):
    """For each unordered bin pair, orient the smaller bin toward the larger."""
    D = 3**k
    A = 1 << (m + h)
    for profile, words in sorted(classes.items()):
        bins = defaultdict(dict)
        for w, y in words.items():
            c = constant(w)
            assert (A * y - c) % D == 0
            bins[y // g][c] = (code(w, m, 2), code(w, m, 4))
        assert sum(map(len, bins.values())) == len(words)
        occupied = sorted((z, b) for z, b in bins.items() if len(b) >= 9)
        for (z, left), (zz, right) in combinations(occupied, 2):
            hist = Counter(y - x for x in left for y in right)
            for t, r in hist.items():
                if r < 9:
                    continue
                pairs = [(v, right[x + t]) for x, v in left.items() if x + t in right]
                assert t and len(pairs) == r
                eq = tuple(sum(a[i] == b[i] for a, b in pairs) for i in (0, 1))
                assert eq[0] <= eq[1] <= r
                yield profile, z, zz, t, r, *eq


def rows(m, k, h):
    *_, g, R, classes = groups(m, k, h)
    bins = [[0] * 7 for _ in range(3)]
    for _, _, _, t, r, a, b in matches(m, k, h, classes, g):
        out = bins[region(t, m)]
        out[0] += 2
        out[1] = max(out[1], r)
        # Include the inverse translation. All nine positions stay distinct.
        for j, n in enumerate((r, a, b, r - a, r - b), 2):
            out[j] += 2 * perm(n, 9)
    for i, out in enumerate(bins):
        yield (m, k, h, g, R, i, *out)


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    for args in CASES:
        writer.writerows(rows(*args))
