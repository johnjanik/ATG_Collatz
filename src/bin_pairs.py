"""Count recurring gap vectors of actual Collatz words at lowered depths."""

import csv
import sys
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, pairwise
from math import comb

from compatible_middle import constant
from scattered_bins import groups

# m, k, h, prefix length, weight at m-7 (-1 means no such cut), threshold, arity
CASES = [
    (19, 12, 10, 5, 9, 2, 2),
    (22, 14, 12, 6, 11, 3, 2),
    (22, 14, 10, 5, 11, 6, 2),
    (22, 14, 10, 5, 11, 9, 9),
    (22, 14, 10, 5, -1, 9, 2),
    (22, 14, 10, 5, -1, 17, 2),
    (22, 14, 10, 5, -1, 17, 9),
    (22, 14, 8, 2, 11, 32, 2),
]
HEADER = [
    "m",
    "k",
    "h",
    "a",
    "weight",
    "threshold",
    "arity",
    "G",
    "bins",
    "hits",
    "tuples",
    "patterns",
    "shared",
    "peak_bins",
    "repeated_tuples",
    "shared_by_3",
    "common_3",
]


@cache
def get_groups(m, k, h):
    return groups(m, k, h)


def population(case):
    m, k, h, a, v, cutoff, q = case
    J, _j, _r, G, R, classes = get_groups(m, k, h)
    assert a <= 2 * J
    bins = defaultdict(list)
    for word, y in classes[a, 0].items():
        if v < 0 or (word % (1 << (m - 7))).bit_count() == v:
            z, nu = divmod(y, G)
            bins[z].append((nu, word))
    bins = {z: sorted(col) for z, col in bins.items() if len(col) >= cutoff}
    assert cutoff >= q and bins and len(bins) <= R
    total = Counter()
    support = Counter()
    at_three = Counter()
    fixed = (464, 194, 14)
    for z, col in bins.items():
        here = Counter()
        for row in combinations(col, q):
            d = tuple(val - row[0][0] for val, _ in row[1:])
            here[d] += 1
            yield z, row, d
        assert sum(here.values()) == comb(len(col), q)
        total.update(here)
        support.update(here.keys())
        if z in fixed:
            at_three.update(here.keys())
    common = sum(n == 3 for n in at_three.values())
    if case == (22, 14, 10, 5, -1, 17, 9):
        tails = set.intersection(
            *({(val, w >> a) for val, w in bins[z]} for z in fixed)
        )
        assert len(tails) == 12
        shared_patterns = {
            tuple(u - row[0][0] for u, _ in row[1:])
            for row in combinations(sorted(tails), 9)
        }
        assert len(shared_patterns) == comb(12, 9)
        assert shared_patterns == {d for d, n in support.items() if n >= 3}
        assert all(at_three[d] == support[d] == 3 for d in shared_patterns)
    yield (
        *case,
        G,
        len(bins),
        sum(map(len, bins.values())),
        sum(total.values()),
        len(total),
        sum(n >= 2 for n in support.values()),
        max(support.values()),
        sum(total[d] for d, n in support.items() if n >= 2),
        sum(n >= 3 for n in support.values()),
        common,
    )


def verify(case):
    """Check each pair with a fixed anchor, including the exact terminal link.

    All coordinates of a tuple use the same anchor. Cache the two-word
    calculation, but verify its membership in every tuple.
    """
    m, k, h, a, v, _cutoff, _q = case
    cuts = [0, a] + ([m - 7] if v >= 0 else []) + [m]
    D, A = 3**k, 1 << (m + h)
    seen = [{} for _ in cuts[:-1]]

    @cache
    def pair(w, u, gap):
        delta = constant(u) - constant(w)
        assert (delta - A * gap) % D == 0
        history = 0
        for i, (t, end) in enumerate(pairwise(cuts)):
            b = end - t
            mask = (1 << b) - 1
            first, second = (w >> t) & mask, (u >> t) & mask
            assert first.bit_count() == second.bit_count()
            scale = 3 ** ((w >> t).bit_count())
            after = 3 ** ((w >> end).bit_count())
            T = constant(second) - constant(first)
            Z = -pow(3 ** first.bit_count(), -1, 1 << b) * T % (1 << b)
            residual = constant(u >> end) - constant(w >> end)
            assert delta == history + (after * T << t) + (residual << end)
            assert history % scale == 0
            assert (delta - history) % (1 << t) == 0
            assert (-(delta - history) // (1 << t) * pow(scale, -1, 1 << b)) % (
                1 << b
            ) == Z
            if end == m:
                assert (delta - history) >> t == T and residual == 0
            # For a previously encountered local integer gap, test the
            # congruence used in the spacing lemma, including exact equality.
            d0, s0 = seen[i].setdefault(T, (gap, residual))
            assert ((A >> end) * (gap - d0) - (residual - s0)) % scale == 0
            history += after * T << t
        assert history == delta
        return True

    for entry in population(case):
        if len(entry) == len(HEADER):
            return entry
        _z, row, d = entry
        assert all(pair(row[0][1], u, g) for (_, u), g in zip(row[1:], d, strict=True))
    raise AssertionError("missing counts")


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    for case in CASES:
        out.writerow(verify(case))
