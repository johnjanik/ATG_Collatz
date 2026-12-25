"""Exact common-digit intersections and pair disagreements on small fibers."""

import csv
import sys
from collections import Counter, defaultdict
from itertools import combinations
from math import factorial

from check_sieve import viable


def words(m, k):
    # Keep the least input for each endpoint modulo Q.
    reps = {}
    for t, x, c in viable(m, k):
        reps.setdefault(t % (1 << m), (x, c))
    return list(reps.values())


def parity(x, m):
    digits = 0
    for j in range(m):
        if x % 2:
            digits |= 1 << j
            x = (3 * x + 1) // 2
        else:
            x //= 2
    return digits


def fibers(m, k, h):
    q, d, H = 1 << m, 3**k, 1 << h
    V = (d + k * d // (3 * q)) // H
    reps = words(m, k)
    groups = defaultdict(list)
    for v in range(-V, V + 1):
        z, r = divmod(q * H * v, d)
        for x, c in reps:
            groups[c - r].append((v, z, x))
    return groups


def distribution(m, k, h):
    """Count nine distinct lifts. Merge repeated lists before expanding."""
    q, d, H = 1 << m, 3**k, 1 << h
    V = (d + k * d // (3 * q)) // H
    assert 2 * V + 1 < d
    # Keep just the input for each hit. Each v and each x occur at most once.
    groups = defaultdict(list)
    offsets = [q * H * v % d for v in range(-V, V + 1)]
    for x, c in words(m, k):
        for r in offsets:
            groups[c - r].append(x)
    by_list = Counter(tuple(xs) for xs in groups.values() if len(xs) >= 9)
    hist = Counter()
    for xs, freq in by_list.items():
        ps = [parity(x, m) for x in xs]
        for subset in combinations(ps, 9):
            score = sum((x ^ y).bit_count() for x, y in combinations(subset, 2))
            hist[score] += freq * factorial(9)
    return hist


CASES = [(12, 8, 5), (14, 9, 6), (15, 10, 7), (19, 12, 10), (19, 12, 11), (19, 12, 18)]


def rows():
    for m, k, h in CASES:
        result = distribution(m, k, h)
        for score, c in sorted(result.items()) or [(0, 0)]:
            yield m, k, h, score, c


if __name__ == "__main__":
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(["m", "k", "h", "pair_disagreements", "ordered_distinct"])
    w.writerows(rows())
