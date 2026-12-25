"""Exact overlaps, residue grids and mixed exposures at fixed signed endpoints."""

import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from math import prod

from balanced_paths import CASES, Path
from check_sieve import viable

OVERLAP = [
    "m",
    "k",
    "h",
    "address",
    "profile",
    "cut",
    "hits",
    "live",
    "max_guard",
    "bits",
    "lifts",
    "words",
    "joint_lifts",
    "joint_words",
    "max_abs_error",
]
GRID = [
    "i",
    "j",
    "total",
    "gain2_num",
    "gain2_den",
    "gain3_num",
    "gain3_den",
    "gain2_pool_num",
    "gain2_pool_den",
    "gain3_pool_num",
    "gain3_pool_den",
    "chosen",
]


def signed(path):
    d = 3**path.k
    u = path.u if 3 * path.u <= path.k * d else path.u - (1 << path.n)
    assert -d < u <= path.k * d // 3
    return u


def candidates(path, t):
    """Return (lift, full word) -> integer error in units of 2^t 3^r."""
    m, k, h = path.m, path.k, path.h
    u = signed(path)
    tags = {}
    guard = 0
    for w in {w for _, w in path.rows[t].values()}:
        g = 3 ** (k - w)
        guard = max(guard, path.n - t - (g.bit_length() - 1))
        table = defaultdict(list)

        def search(j, weight, c, mask, table=table, g=g):
            if j == m:
                table[c % g].append((mask, c))
                return
            for bit in (0, 1):
                nxt = weight + bit
                if path.ways(j + 1, nxt):
                    add = (1 << (j - t)) * 3 ** (k - nxt) if bit else 0
                    search(j + 1, nxt, c + add, mask + (bit << j))

        search(t, w, 0, 0)
        tags[w] = table
    results = {}
    for v, (_, w) in path.rows[t].items():
        z = u + (v << (m + h)) % 3**k
        mask = wt = 0
        for j in range(t):
            if z % 2:
                wt += 1
                z -= 3 ** (k - wt)
                mask += 1 << j
            z //= 2
        assert wt == w
        g = 3 ** (k - w)
        for bits, c in tags[w][z % g]:
            d = (c - z) // g
            assert d * g == c - z and abs(d) * g << t < (1 << path.n)
            assert not d or d % (1 << (path.n - t - (g.bit_length() - 1)))
            results[v, mask + bits] = d
    exact = [v for (v, _), d in results.items() if not d]
    assert sorted(exact) == sorted(path.hits)
    return guard, results


def overlap_rows():
    for case in CASES[:7]:
        m, k, h, u, flag = case
        path = Path(*case)
        splits = [m - w for w in (min(12, m - 1), 8, 5)]
        tables = [candidates(path, t) for t in splits]
        for b in range(max(g for g, _ in tables) + 1):
            lifts = words = None
            for t, (guard, full) in zip(splits, tables, strict=True):
                selected = {key for key, d in full.items() if d % (1 << b) == 0}
                current = {v for v, _ in selected}
                words = selected if words is None else words & selected
                lifts = current if lifts is None else lifts & current
                yield [
                    m,
                    k,
                    h,
                    u,
                    int(flag),
                    t,
                    len(path.hits),
                    len(path.rows[t]),
                    guard,
                    b,
                    len(current),
                    len(selected),
                    len(lifts),
                    len(words),
                    max(abs(full[x]) for x in selected),
                ]


def gain(children, fixed):
    """Conditional child factor for the specified slots, then pooled slots."""
    b = len(children)
    rows = [
        [row[v] for v in fixed] + [sum(row.values())] * (9 - len(fixed))
        for row in children
    ]
    return F(b**8 * sum(map(prod, rows)), prod(map(sum, zip(*rows, strict=True))))


def grid_rows():
    path = Path(*CASES[1])
    m, k, h = path.m, path.k, path.h
    u = signed(path)
    constants = [c for _, _, c in viable(m, k)]
    assert len(constants) == path.words
    shifts = {v: (v << (m + h)) % 3**k for v in range(-path.radius, path.radius + 1)}
    fixed = sorted(path.hits)[:9]
    assert len(fixed) == 9

    @cache
    def hist(mod):
        return Counter(c % mod for c in constants)

    @cache
    def counts(mod, a):
        residues = hist(mod)
        return {v: residues[(a + r) % mod] for v, r in shifts.items()}

    rows = {}
    for i in range(path.n):
        j = 0
        while (p := (1 << i) * 3**j) < 1 << path.n:
            a = u % p
            parent = counts(p, a)
            children = [[counts(b * p, a + c * p) for c in range(b)] for b in (2, 3)]
            for level in children:
                assert all(sum(x[v] for x in level) == parent[v] for v in shifts)
                if len(level) * p >= 1 << path.n:
                    assert [
                        v
                        for v, n in counts(len(level) * p, u % (len(level) * p)).items()
                        if n
                    ] == path.hits
            factors = [
                gain(level, slots) for slots in (fixed, []) for level in children
            ]
            rows[i, j] = [
                i,
                j,
                sum(parent.values()),
                *(z for f in factors for z in (f.numerator, f.denominator)),
                0,
            ]
            j += 1
    i = j = 0
    while (i, j) in rows:
        r = rows[i, j]
        b = 2 if r[3] * r[6] <= r[4] * r[5] else 3
        r[-1] = b
        i += b == 2
        j += b == 3
    yield from rows.values()


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    if "--grid" in sys.argv:
        out.writerow(GRID)
        out.writerows(grid_rows())
    else:
        out.writerow(OVERLAP)
        out.writerows(overlap_rows())
