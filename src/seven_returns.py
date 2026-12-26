"""Transport a fixed seven-word history and count its ordered extensions.

Everything in a column is indexed by the same translated seven. Integer
differences on the two last pieces, together with one first link, identify
the extra slot everywhere in that column.
"""

import csv
import sys
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, product

from scattered_bins import paths
from terminal_cores import INV, D, G, constant, pieces

HISTORIES = (
    (7, 16, 25, 34, 38, 49, 68),
    (2, 13, 15, 21, 39, 43, 54),
    (16, 25, 34, 38, 49, 68, 75),
    (7, 16, 25, 34, 38, 68, 78),
)
TESTS = ((4, 4), (4, 8), (4, 16), (8, 8))
BANDS = (32, 64, 96, 128, 192)
HEADER = (
    "history",
    "row_quota",
    "column_quota",
    "minimum_size",
    "embeddings",
    "bins",
    "one_slot",
    "independent_keys",
    "intersect_keys",
    "stable_keys",
    "interior_keys",
    "single_incidence_bound",
    "joint_size_bound",
    "stable_incidences",
    "used_sevens",
    "max_anchors",
    "max_degree",
    "max_mates",
    "repeat_anchors",
    "same_pair_returns",
)
FIRST = sorted(c for _, c in paths(12, 8))
ROWS = [constant(w) for w in pieces(12)]
COLS = [constant(w) for w in pieces(13)]
N, M = len(ROWS), len(COLS)
assert (len(FIRST), N, M) == (85, 16, 30)
BASE = (1 << M) - 1
STRIPE = sum(1 << (i * M) for i in range(N))


def bits(x):
    while x:
        h = x & -x
        yield h.bit_length() - 1
        x -= h


def stable(t, a, b):
    """a possible rows per column, b possible columns per row."""
    while t.bit_count() >= a * b:
        old = t
        for j in range(M):
            mask = STRIPE << j
            if (t & mask).bit_count() < a:
                t &= ~mask
        for i in range(N):
            mask = BASE << (i * M)
            if (t & mask).bit_count() < b:
                t &= ~mask
        if t == old:
            return t
    return 0


def gaps(seq, need):
    domain = Counter()
    for i, x in enumerate(seq):
        for y in seq:
            domain[y - x] |= 1 << i
    return [(d, mask) for d, mask in domain.items() if mask.bit_count() >= need]


def support(history, a, b):
    """Construct columns via the interval between the two extremal labels."""
    root = FIRST[history[0]]
    assert set.intersection(*[{c - FIRST[t] for c in FIRST} for t in history]) == {0}

    def offset(u, v, w):
        return INV * (u * 3**16 + (v * 3**8 << 12) + (w << 24)) % D

    def center(t):
        return (t + D // 2) % D - D // 2

    delta = [center(offset(FIRST[t] - root, 0, 0)) for t in history]
    low, high = min(delta), max(delta)
    labels = [offset(root, u, v) for u, v in product(ROWS, COLS)]
    levels = [z % G for z in labels]
    full = sum(1 << n for n, z in enumerate(levels) if -low <= z < G - high)
    bins = len({labels[j] // G for j in bits(full)})
    raw_counts = Counter()
    inner = Counter()
    for (v, r), (w, c) in product(gaps(ROWS, a), gaps(COLS, b)):
        mask = full & sum(c << (M * i) for i in bits(r))
        if mask.bit_count() < a * b:
            continue
        for p, z in enumerate(FIRST):
            if not v and not w and p in history:
                continue
            d = center(offset(z - root, v, w))
            if max(high, d) - min(low, d) >= G:
                continue
            # Only a single end of the common interval can move.
            inside = low <= d <= high
            raw = (
                mask
                if inside
                else sum(1 << j for j in bits(mask) if 0 <= levels[j] + d < G)
            )
            if raw.bit_count() >= a * b:
                raw_counts[raw] += 1
                if inside:
                    inner[raw] += 1
    fold = {t: stable(t, a, b) for t in raw_counts}
    counts, inside_counts = Counter(), Counter()
    for t, n in raw_counts.items():
        if fold[t]:
            counts[fold[t]] += n
            inside_counts[fold[t]] += inner[t]
    return full, bins, counts, inside_counts


def rows(h, a, b):
    full, bins, counts, inner = support(HISTORIES[h - 1], a, b)
    thresholds = tuple(n for n in BANDS if n >= a * b)
    opts = [t for t in counts if t.bit_count() >= thresholds[0]]
    result = {n: Counter() for n in thresholds}
    degrees = {n: Counter() for n in thresholds}
    mates = {n: Counter() for n in thresholds}

    @cache
    def joint(t):
        return stable(t, a, b)

    for u, v in combinations_with_replacement(opts, 2):
        # For identical columns delete the diagonal even if the column has
        # several different labels. For different columns restore both orders.
        count = counts[u] * (counts[v] - (u == v)) * (1 if u == v else 2)
        meet = u & v
        if not count or meet.bit_count() < thresholds[0]:
            continue
        keep = joint(meet)
        size = keep.bit_count()
        for n in thresholds:
            if n > meet.bit_count():
                break
            stats = result[n]
            stats["before"] += count
            stats["mass"] += count * meet.bit_count()
            if size < n:
                continue
            stats["keys"] += count
            stats["inside"] += inner[u] * (inner[v] - (u == v)) * (1 if u == v else 2)
            stats["returns"] += count * size * (size - 1)
            for k in bits(keep):
                degrees[n][k] += count
                mates[n][u, k] += counts[v] - (u == v)
                if u != v:
                    mates[n][v, k] += counts[u]

    for n in thresholds:
        stats = result[n]
        possible = sum(counts[t] for t in opts if t.bit_count() >= n)
        loose = Counter()
        for t in opts:
            if t.bit_count() >= n:
                for k in bits(t):
                    loose[k] += counts[t]
        singles = sum(d * (d - 1) for d in loose.values())
        anchors = Counter()
        for u, k in mates[n]:
            anchors[k] += counts[u]
        assert set(anchors) == set(degrees[n])
        assert sum(mates[n][u, k] * counts[u] for u, k in mates[n]) == sum(
            degrees[n].values()
        )
        yield [
            h,
            a,
            b,
            n,
            full.bit_count(),
            bins,
            possible,
            possible * (possible - 1),
            stats["before"],
            stats["keys"],
            stats["inside"],
            singles,
            stats["mass"],
            sum(degrees[n].values()),
            len(anchors),
            max(anchors.values(), default=0),
            max(degrees[n].values(), default=0),
            max(mates[n].values(), default=0),
            sum(v * (v - 1) for v in anchors.values()),
            stats["returns"],
        ]
    joint.cache_clear()


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    for h, (a, b) in product(range(1, len(HISTORIES) + 1), TESTS):
        writer.writerows(rows(h, a, b))
        sys.stdout.flush()
