"""Count partners through all block cuts, with a common anchor suffix.

The state is a multiset of quotients. A memoized single-pair recursion only
removes a quotient if it has no possible suffix completion. The population
recursion always uses one and the same anchor block for its entire multiset.
"""

import csv
import sys
from collections import Counter
from functools import cache
from math import prod

from joint_profiles import strings
from lift_cycles import minimum_weight, problem

CASES = [
    (m, 0)
    for m in (19, 30, 38, 41, 60, 85, 115, 122, 123, 140, 150, 160, 170, 180, 190)
]
CASES += [(m, 1) for m in (60, 85, 95, 101, 104, 107, 115)]


def profile(m, h, j, k, extra):
    s = w = 0
    desc = []
    while s < h:
        end = min(h, j + (3**w - 1).bit_length())
        f = min(k, minimum_weight(end) + extra)
        assert s < end and w <= f <= w + end - s
        desc.append((s, w, end, f))
        s, w = end, f
    desc.append((s, w, m, k))
    return tuple(desc)


def candidates(m, k, h):
    """Gamma as (difference of remainders, difference of lift indices)."""
    D = 3**k
    V = (D + k * D // (3 << m)) >> h
    assert 4 * V < D
    yield 0, 0
    for d in range(-2 * V, 2 * V + 1):
        if d:
            r = (d << (m + h)) % D
            yield r, d
            yield r - D, d


def local_steps(k, desc):
    out = []
    for s, w, end, f in desc:
        shift = end - s
        mask = (1 << shift) - 1
        codes = [p * 3 ** (k - f) for _, p, _ in strings(s, w, end, f)]
        lookup = {c & mask: c for c in codes}
        assert len(lookup) == len(codes) > 0
        out.append((shift, mask, codes, lookup))
    return out


def run(m, k, h, desc):
    D = 3**k
    V = (D + k * D // (3 << m)) >> h
    steps = local_steps(k, desc)
    sizes = [len(codes) for _, _, codes, _ in steps]
    paths = prod(sizes)

    @cache
    def edges(i, q):
        """Only anchors for which the quotient can still reach zero."""
        if i == len(steps):
            return q == 0
        shift, mask, codes, lookup = steps[i]
        out = []
        for a, c in enumerate(codes):
            v = c + q
            y = lookup.get(v & mask)
            if y is None:
                continue
            r = (v - y) >> shift
            if not r or edges(i + 1, r):
                out.append((a, r))
        return tuple(out)

    # The fixed partner q=0 is implicit. More occurrences of 0 in the
    # multiset are additional successful partners and must not be discarded.
    possible = sorted((q, d) for q, d in candidates(m, k, h) if q and edges(0, q))
    all_starts = Counter({tuple(q for q, _ in possible): 1})
    exact_starts = Counter()
    for v in range(-V, V + 1):
        r = (v << (m + h)) % D
        exact_starts[
            tuple(q for q, d in possible if abs(v + d) <= V and 0 <= r + q < D)
        ] += 1

    def populations(states):
        peak = len(states)
        for i, size in enumerate(sizes):
            new = Counter()
            for S, n in states.items():
                if not S or S[0] == S[-1] == 0:
                    new[S] += n * size
                    continue
                live = {}
                zeros = S.count(0)
                for q in S:
                    if q:
                        for a, r in edges(i, q):
                            live.setdefault(a, []).append(r)
                if len(live) < size:
                    new[(0,) * zeros] += n * (size - len(live))
                for cur in live.values():
                    cur.extend([0] * zeros)
                    new[tuple(sorted(cur))] += n
            states = new
            peak = max(peak, len(states))
        assert all(not any(S) for S in states)
        return Counter({1 + len(S): n for S, n in states.items()}), peak

    exact, p0 = populations(exact_starts)
    pooled, p1 = populations(all_starts)
    assert sum(exact.values()) == paths * (2 * V + 1) and sum(pooled.values()) == paths
    assert all(n % j == 0 for j, n in exact.items())

    def moment(X):
        return sum(v * j**8 for j, v in X.items())

    assert moment(exact) <= (2 * V + 1) * moment(pooled) <= 11**8 * moment(exact)
    edges.cache_clear()
    return V, paths, len(possible) + 1, p0, p1, exact, pooled


def rows():
    for m, e in CASES:
        k, h, j = problem(m)
        desc = profile(m, h, j, k, e)
        V, n, r, p0, p1, X, Y = run(m, k, h, desc)
        for a in sorted(X.keys() | Y.keys()):
            yield m, k, h, j, e, len(desc), V, n, r, p0, p1, a, X[a], Y[a]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "m",
            "k",
            "h",
            "J",
            "extra",
            "blocks",
            "V",
            "words",
            "viable",
            "peak_exact",
            "peak_pooled",
            "size",
            "exact_anchors",
            "pooled_anchors",
        ]
    )
    writer.writerows(rows())
