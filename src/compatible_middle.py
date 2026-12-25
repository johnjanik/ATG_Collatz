"""Middle translations with a common anchor, checked against integer endpoints."""

import csv
import sys
from collections import Counter, defaultdict
from functools import cache

from check_sieve import viable
from shared_digits import parity

CASES = [
    (9, 6, 7, 4, 1),
    (12, 8, 10, 4, 2),
    (12, 8, 8, 1, 5),
    (19, 12, 18, 1, 2),
    (19, 12, 18, 4, 1),
    (19, 12, 16, 4, 2),
    (19, 12, 14, 4, 3),
]
HEADER = [
    "m",
    "k",
    "h",
    "i",
    "j",
    "radius",
    "groups",
    "words",
    "largest_middle",
    "largest_boundary",
    "max_Z",
    "sum_group_M",
    "L_times_T",
    "full_M",
]


def constant(w):
    # Process the bits of the local word from low to high, allowing trailing zeros.
    c = 0
    for i in range(w.bit_length()):
        if (w >> i) & 1:
            c = 3 * c + (1 << i)
    return c


@cache
def words(m, k):
    return [(parity(x, m), c) for _, x, c in viable(m, k)]


def calculate(m, k, h, i, j):
    assert i + j < k
    D = 3**k
    V = (D + k * D // (3 << m)) >> h
    A = 1 << (m + h)
    P = (1 << i) * 3**j
    shifts = [(A * v) % D for v in range(-V, V + 1)]
    pool = {}
    for d in range(-2 * V, 2 * V + 1):
        r = (A * d) % D
        for q in [r, r - D] if r else [0]:
            assert q % P not in pool
            pool[q % P] = q, d
    assert len(pool) == 8 * V + 1
    groups = defaultdict(list)
    for w, c in words(m, k):
        a = (w % (1 << i)).bit_count()
        b = 1
        while (w >> (m - b)).bit_count() < j:
            b += 1
        groups[a, b].append((w, c))
    total = proxy = max_x = max_y = peak = 0
    all_values = Counter()
    for (a, b), pairs in groups.items():
        X = set()
        outer = {}
        direct = Counter()
        for w, c in pairs:
            head, tail = w % (1 << i), w >> (m - b)
            middle = constant((w % (1 << (m - b))) >> i)
            B = 3 ** (k - a) * constant(head) + (1 << (m - b)) * constant(tail)
            assert B + P * middle == c
            outer[head, tail] = B
            X.add(middle)
            direct.update(c - r for r in shifts)
        assert len(X) * len(outer) == len(pairs)
        max_x = max(len(X), max_x)
        max_y = max(len(outer), max_y)
        peak = max(peak, max(direct.values()))
        all_values.update(direct)
        moment = unweighted = 0
        replay = Counter()
        for B0 in outer.values():
            eligible = []
            for B in outer.values():
                if (B - B0) % P in pool:
                    q, d = pool[(B - B0) % P]
                    assert (q + B0 - B) % P == 0
                    # Interchange the anchor sum with the eight partner sums.
                    anchors = [
                        r
                        for v, r in enumerate(shifts, -V)
                        if -V <= v + d <= V and 0 <= r + q < D
                    ]
                    eligible.append(((q + B0 - B) // P, anchors))
            for x in X:
                counts = Counter()
                n = 0
                for offset, anchors in eligible:
                    if x + offset in X:
                        counts.update(anchors)
                        n += 1
                assert len(counts) == len(shifts)
                for r, z in counts.items():
                    u = B0 + P * x - r
                    assert direct[u] == z
                    replay[u] += z**8
                    moment += z**8
                unweighted += len(shifts) * n**8
        assert replay == {u: z**9 for u, z in direct.items()}
        assert moment <= unweighted <= 11**8 * moment
        total += moment
        proxy += unweighted
    return (
        m,
        k,
        h,
        i,
        j,
        V,
        len(groups),
        len(words(m, k)),
        max_x,
        max_y,
        peak,
        total,
        proxy,
        sum(z**9 for z in all_values.values()),
    )


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    out.writerows(calculate(*case) for case in CASES)
