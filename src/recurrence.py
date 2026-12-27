"""Rank-two recurrence on actual Collatz words at a reduced quotient depth.

The ordered edges of the square join its two color classes. Each edge has a
parallel copy with the very same three signed fine differences. Grouping by
fine shifts avoids relying on the construction for any multiplicity.
"""

import csv
import sys
from collections import Counter, defaultdict
from itertools import permutations, product
from math import prod

from collision_arrays import D, G, INV, ORDERS, phase, sub
from rectangle_pairs import lists, stable

ANCHOR = (569207, 186457951)
SHARED = (
    ((452443, 154658207), (452443, 96106159)),
    ((642399, 164224727), (642399, 83290935)),
    ((433279, 115759967), (433279, 57899807)),
    ((588475, 104314655), (588475, 149802861)),
    ((452443, 191568375), (452443, 95453135)),
)
LAYERS = (437599, 375215, 211947, 614107)
PRIVATE = (
    (58289775, 187814903, 118356575, 54918523, 191404991, 16590839, 104287739),
    (41319263, 160385021, 119906267, 24561631, 182888379, 186300127, 108622319),
    (63241195, 154889823, 75425403, 26140631, 174814461, 114214877, 28441455),
)
HEADER = (
    "shared_mask", "shift21", "gap", "hamming", "cells", "anchors", "bins",
    "roots_per_pair", "pairs", "private_degree", "shared_degree", "m123", "m132",
    "m213", "m231", "m312", "m321", "full_array", "joint_energy",
)


def table():
    lo = phase(ANCHOR)
    xs, ys, _, rs, cs = lists()
    tail = [(r * 3**6 << 61) + (c << 72) for r, c in product(rs, cs)]
    masks = set()
    for end in SHARED[3]:
        hi = phase(end)
        mask = sum(1 << i for i, t in enumerate(tail)
                   if (lo + t * INV) // G == (hi + t * INV) // G)
        masks.add(stable(mask, 6, 6))
    (mask,) = masks
    bins = set()
    for u, v in product(xs, ys):
        early = u * 3**49 + (v * 3**44 << 4)
        bins.update(((lo + INV * (early + t)) % D) // G
                    for i, t in enumerate(tail) if mask >> i & 1)
    anchors = len(xs) * len(ys) * mask.bit_count()
    return mask.bit_count(), anchors, len(bins), anchors * (len(xs)-1) * (len(ys)-1)


def incidence():
    # The shared histories are common to all private choices in a given row.
    groups = defaultdict(list)
    for digits in product(*PRIVATE):
        for a, b in permutations(range(4), 2):
            if (a ^ b) not in (1, 2):
                continue
            p = [(LAYERS[a], y) for y in digits]
            q = [(LAYERS[b], y) for y in digits]
            assert list(map(phase, p)) == sorted(map(phase, p))
            lines = tuple(tuple(sub(q[j], p[i]) for i, j in enumerate(order))
                          for order in ORDERS)
            shift = lines[0][0][0]
            assert lines[0] == ((shift, 0),) * 3
            delta = phase(q[0]) - phase(p[0])
            assert all(phase(y) - phase(x) == delta for x, y in zip(p, q))
            groups[shift].append((lines, tuple(sub(x, ANCHOR) for x in p),
                                  delta, (LAYERS[a] ^ LAYERS[b]).bit_count()))
    return groups


def rows():
    counts = table()
    groups = incidence()
    shared = [tuple(sub(row, ANCHOR) for row in u) for u in product(*SHARED)]
    shared_degree = min(min(Counter(r[:i] + r[i+1:] for r in shared).values())
                        for i in range(5))
    for mask in range(32):
        for shift, group in sorted(groups.items()):
            full = Counter(line for line, *_ in group)
            hist = [Counter(line) for line in zip(*(r[0] for r in group))]
            degrees = [Counter(p[:i] + p[i+1:] for _, p, *_ in group) for i in range(3)]
            private_degree = min(min(t.values()) for t in degrees)
            stats = Counter()
            for line, p, gap, dist in group:
                m = tuple(h[v] for h, v in zip(hist, line))
                stats[(gap, dist, m, full[line])] += 1
            for (gap, dist, m, mult), n in sorted(stats.items()):
                yield (mask, shift, gap, dist, *counts, n, private_degree, shared_degree,
                       *m, mult, n * prod(v-1 for v in m))


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    out.writerows(rows())
