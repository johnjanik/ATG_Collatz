"""Divisor distributions on a rank-two line of genuine Collatz triples."""

import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import gcd

from rectangle_pairs import lists, stable
from stride import D, G, INV, MOD, WIDTH, catalog

SHARED = (295567, 412367, 572320, 1575191, 1578758, 2597855)
ENDS = (14, 38, 7)
UNIT = 3**16
POWERS = (0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24)
HEADER = (
    "prefix", "log_length", "first_faces", "partners", "occupied_divisors",
    "pair_faces", "active_faces", "pair_near", "weighted_near", "single_max",
    "two_max", "weighted_single", "weighted_two", "pooled_num", "pooled_den",
    "separate_num", "separate_den",
)


def layers():
    words = catalog()
    phases = {w: p for p, w in words.items()}
    assert all(x in words for x in SHARED)
    lines = {}
    for w in phases:
        if w >> 13 != ENDS[0]:
            continue
        u = w % 8192
        row = tuple((phases[u + (v << 13)]-SHARED[0]+MOD//2) % MOD-MOD//2
                    for v in ENDS)
        if max((*row, SHARED[-1]-SHARED[0])) - min((*row, 0)) < WIDTH:
            assert tuple(x-row[0] for x in row) == (0, 67222851, 92064593)
            lines[u] = row
    return lines


def compatible(p, q):
    # Equal cardinality subset sums may coincide only by the conserved forms.
    points = tuple(x-SHARED[0] for x in SHARED) + p + q
    if len(set(points)) != 12:
        return False
    sums = {(0, 0): (0, 0, 0, 0)}
    for i, x in enumerate(points):
        for (k, val), (a, b, c, d) in list(sums.items()):
            profile = (a + ((1 << i) if i < 6 else 0),
                       b + (i in (7, 10)), c + (i in (8, 11)), d + (i >= 9))
            if sums.setdefault((k+1, val+x), profile) != profile:
                return False
    return True


def masks(lines):
    # Each bit is one terminal cell and one choice of two second-axis values.
    xs, ys, _, rs, cs = lists()
    tails = [(r*3**6 << 31) + (c << 42) for r, c in product(rs, cs)]
    base = {}
    for a, b in product(xs, ys):
        early = a*3**30 + (b << 4)*3**25
        base[a, b] = [(SHARED[0]*3**13 + (early+t)*INV) % G for t in tails]
    out = {}
    for u, row in lines.items():
        l = -min(0, row[0])*3**13
        r = G-max(SHARED[-1]-SHARED[0], row[2])*3**13
        cell = {k: stable(sum(1 << j for j, t in enumerate(seq) if l <= t < r), 6, 6)
                for k, seq in base.items()}
        both = [cell[xs[0], b] & cell[xs[1], b] for b in ys]
        out[u] = sum((b & c) << (900*j) for j, (b, c) in enumerate(combinations(both, 2)))
    return out


def graph():
    lines = layers()
    tables = masks(lines)
    edges = defaultdict(list)
    for u, v in combinations(sorted(lines), 2):
        mask = tables[u] & tables[v]
        if not mask or not compatible(lines[u], lines[v]):
            continue
        delta = tuple((y-x)*3**13 for x, y in zip(lines[u], lines[v]))
        g = gcd(*delta)
        assert g and g % UNIT == 0
        edges[u].append((g//UNIT, mask))
        edges[v].append((g//UNIT, mask))
    return tables, edges


def core(g):
    if g:
        g //= g & -g
        while g % 3 == 0:
            g //= 3
    return g


def histogram(mates):
    # Compress the columns of the incidence matrix by their support.
    parts = {0: (1 << 18900)-1}
    for j, (g, cells) in enumerate(mates):
        following = {}
        for mask, old in parts.items():
            if old & cells:
                following[mask | (1 << j)] = old & cells
            if old & ~cells:
                following[mask] = old & ~cells
        parts = following
    return {k: v.bit_count() for k, v in parts.items() if k}


def bucket_energy(seq, width):
    cnt = Counter()
    for g, mult in seq:
        cnt[g//width] += mult
    return Fraction(sum(v*v for v in cnt.values()), sum(cnt.values()))


def maxima(seq, width):
    # Each nonempty progression can start at its first occupied divisor.
    points = sorted({g for g, _ in seq})
    allsets = set()
    for i, g in enumerate(points):
        a = 1
        while a <= max(1, points[-1]-g):
            b = a
            while b <= max(1, points[-1]-g):
                hit = sum(1 << j for j in range(i, len(points))
                          if points[j]-g < width*b and (points[j]-g) % b == 0)
                allsets.add(hit)
                b *= 3
            a *= 2
    # Keep inclusion-maximal sets, enough for all nonnegative weights.
    keep = []
    for mask in sorted(allsets, key=int.bit_count, reverse=True):
        if not any(x & mask == mask for x in keep):
            keep.append(mask)
    deg, val = Counter(), Counter()
    for g, count in seq:
        deg[g] += 1
        val[g] += count

    def weight(mask, counts):
        return sum(counts[g] for i, g in enumerate(points) if mask >> i & 1)

    unions = {a | b for a in keep for b in keep}
    return tuple(max(weight(mask, cnt) for mask in family)
                 for cnt in (deg, val) for family in (keep, unions))


def rows():
    tables, edges = graph()
    for u, mates in sorted(edges.items()):
        vals = [(g, cells.bit_count()) for g, cells in mates]
        local = histogram(mates)
        for k in POWERS:
            width = 1 << k
            near = [(i, j) for i, (a, _) in enumerate(vals) for j, (b, _) in enumerate(vals)
                    if core(abs(a-b)) < width]
            pooled = bucket_energy(vals, width)
            separate = sum(n*bucket_energy([(g, 1) for j, (g, _) in enumerate(vals)
                                             if mask >> j & 1], width)
                           for mask, n in local.items())
            yield (u, k, tables[u].bit_count(), len(vals), len(set(g for g, _ in vals)),
                   sum(n for g, n in vals), sum(local.values()), len(near),
                   sum(vals[i][1]*vals[j][1] for i, j in near),
                   *maxima(vals, width), pooled.numerator, pooled.denominator,
                   separate.numerator, separate.denominator)


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows())
