"""Joint support of two individually pruned keys, grouped by conserved rank."""

import csv
import sys
from collections import defaultdict
from itertools import product

from rectangle_pairs import TESTS
from triple_forms import LIMITS, dimension, dot, prepare

HEADER = (
    "history",
    "rows",
    "columns",
    "minimum",
    "height",
    "rank",
    "key_pairs",
    "joint_cells",
    "roots",
    "faces",
    "early_capacity",
    "full_capacity",
    "faces_early_half",
    "faces_full_half",
    "faces_full_quarter",
    "faces_full_eighth",
    "faces_eight_bins",
    "faces_all_levels",
    "pairs_full_quarter",
    "pairs_eight_bins",
)


def relations(keys):
    """Map disjoint pairs sharing a rectangle to ranks at the three heights.

    Absent pairs are rank zero. A value of -1 means the pair failed the
    requirement that all equalities have the same coefficients on both sides.
    """
    vectors = [
        (x, max(map(abs, x)))
        for x in product(range(-max(LIMITS), max(LIMITS) + 1), repeat=3)
        if x.count(0) < 2
    ]
    index = defaultdict(list)
    ranks = {}
    for i, (t, y, z, gaps, _) in enumerate(keys):
        hit = defaultdict(list)
        row = [(dot(x, gaps), x, h) for x, h in vectors]
        for value, x, h in row:
            for k, x2, h2 in index.get(value, ()):
                t2, y2, z2, _, _ = keys[k]
                if not t & t2 and (y & y2).bit_count() >= 2 and z & z2:
                    hit[k].append((max(h, h2), x if x == x2 else None))
        for k, hits in hit.items():
            r = []
            for height in LIMITS:
                normals = [x for h, x in hits if h <= height]
                r.append(
                    -1 if None in normals else dimension(normals) if normals else 0
                )
            ranks[i, k] = tuple(r)
        for value, x, h in row:
            index[value].append((i, x, h))
    return ranks


def contribution(y, t, yy, tt, c, z):
    # E is the number of oriented two-axis faces at one terminal cell.
    a, b, e = (2 * n * (n - 1) for n in (y, yy, c))
    m, v, w = e * z, a * t, b * tt
    assert m <= min(v, w)
    return (
        1,
        z,
        2 * c * z,
        m,
        z * (a + b) // 2,
        (v + w) // 2,
        m if 4 * e * e >= a * b else 0,
        m if 4 * m * m >= v * w else 0,
        m if 16 * m * m >= v * w else 0,
        m if 64 * m * m >= v * w else 0,
        m if 2 * c >= 8 else 0,
        m if c == 7 else 0,
        int(16 * m * m >= v * w),
        int(c >= 4),
    )


def table(keys):
    codes = relations(keys)
    # Aggregate equal overlap sizes first. Zeroes are the most common.
    counts = defaultdict(int)
    zeroes = (0,) * len(LIMITS)
    compact = [(a, b, c, b.bit_count(), c.bit_count()) for a, b, c, _, _ in keys]
    for i, (x, y, t, ny, nt) in enumerate(compact):
        for k, (xx, yy, tt, nyy, ntt) in enumerate(compact[:i]):
            if x & xx:
                continue
            c, z = (y & yy).bit_count(), (t & tt).bit_count()
            if c >= 2 and z:
                counts[codes.get((i, k), zeroes), ny, nt, nyy, ntt, c, z] += 1
    totals = defaultdict(lambda: [0] * (len(HEADER) - 6))
    for (ranks, *args), times in counts.items():
        values = contribution(*args)
        for h, r in zip(LIMITS, ranks, strict=True):
            if r < 0:
                continue
            assert r in range(3)
            total = totals[h, r]
            for i, v in enumerate(values):
                total[i] += times * v
    for h in LIMITS:
        for r in range(3):
            yield [h, r, *totals[h, r]]


def rows():
    for h in (1, 2):
        for a, b, k in TESTS:
            for data in table(prepare(h, a, b, k)):
                yield [h, a, b, k, *data]


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    out.writerows(rows())
