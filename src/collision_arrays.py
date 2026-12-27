"""A reduced-depth Collatz example with simultaneous matching collisions."""

import csv
import sys
from collections import Counter
from itertools import combinations, permutations, product
from math import prod

from rectangle_pairs import lists, stable
from terminal_cores import constant

# Each pair consists of two little-endian parity strings, length 21 and 29.
SHARED = (
    (569207, 91118845),
    (452443, 97711933),
    (642399, 177108471),
    (433279, 138132859),
    (588475, 50026623),
    (452443, 54173563),
)
BUNDLES = (
    (139394875, 59998059, 30980063),
    (80173823, 181851743, 118726395),
    (36306655, 148795227, 154658207),
    (23326079, 189522811, 178960311),
)
ORDERS = tuple(permutations(range(3)))
D, G, INV = 3**52, 3**44, pow(1 << 95, -1, 3**52)
HEADER = (
    "bundle_p", "mask_p", "bundle_q", "mask_q", "terminal", "anchors",
    "roots", "bins", "splits", "full", "m123", "m132", "m213", "m231",
    "m312", "m321", "energy",
)


def phase(xy):
    x, y = map(constant, xy)
    return ((3**18 * x + (y << 21)) * 3**13 * (1 << 11) * INV) % D


def private(bundle, mask):
    return tuple(
        (SHARED[(mask >> i) & 1][0], y) for i, y in enumerate(BUNDLES[bundle])
    )


def sub(a, b):
    return tuple(constant(x) - constant(y) for x, y in zip(a, b))


def rows():
    xs, ys, _, rs, cs = lists()
    lo, hi = phase(SHARED[0]), phase(SHARED[-1])
    assert lo == min(map(phase, SHARED)) and hi == max(map(phase, SHARED)) < G
    keys = {k: private(*k) for k in product(range(4), range(1, 7))}
    for triple in keys.values():
        a, b, c = map(phase, triple)
        assert lo < a < b < c < hi
    tail = [(r * 3**6 << 61) + (c << 72) for r, c in product(rs, cs)]
    cells = sum(
        1 << i for i, u in enumerate(tail)
        if (lo + u * INV) // G == (hi + u * INV) // G
    )
    assert stable(cells, 6, 6) == cells
    bins = set()
    for x, y in product(xs, ys):
        base = lo + INV * (3**49 * x + (3**44 * y << 4))
        bins.update(((base + INV * u) % D) // G
                    for i, u in enumerate(tail) if cells >> i & 1)
    support = cells.bit_count()
    anchors = len(xs) * len(ys) * support
    roots = anchors * (len(xs) - 1) * (len(ys) - 1)
    edges = {(a, b) for a, b in product(keys, repeat=2)
             if a[0] != b[0] and a[1].bit_count() == b[1].bit_count()}
    splits = Counter()
    for left in combinations(keys, 2):
        for right in combinations(keys, 2):
            if all(pair in edges for pair in combinations(left + right, 2)):
                splits.update(product(left, right))
    labels = {}
    for a, b in edges:
        labels[a, b] = tuple(
            tuple(sub(keys[b][j], keys[a][i]) for i, j in enumerate(order))
            for order in ORDERS
        )
    full = Counter(labels.values())
    hist = [Counter(line) for line in zip(*labels.values())]
    for a, b in sorted(edges):
        lines = labels[a, b]
        m = [table[line] for table, line in zip(hist, lines)]
        yield (*a, *b, support, anchors, roots, len(bins), splits[a, b],
               full[lines], *m, prod(x - 1 for x in m))


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    out.writerows(rows())
