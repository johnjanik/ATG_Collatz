"""Compare direct bin counts with the convolution after revealing ternary digits."""

import csv
import sys
from collections import Counter, defaultdict
from functools import cache

from compatible_middle import constant, words

CASES = [(12, 8, 8), (19, 12, 18), (19, 12, 14), (19, 12, 10), (19, 12, 6)]
HEADER = [
    "m",
    "k",
    "h",
    "j",
    "r",
    "words",
    "classes",
    "peak_mass",
    "sum_mass9",
    "pieces",
    "peak_tail",
    "peak_prefix_mult",
    "peak_bin",
    "sum_bin9",
]


@cache
def sample(m, k):
    return words(m, k)


def rows(m, k, h):
    D = 3**k
    A = 1 << (m + h)
    V = (D + k * D // (3 << m)) >> h
    G, j = 1, 0
    while G * 3 <= 2 * V + 1:
        G *= 3
        j += 1
    inv = pow(A, -1, D)
    pairs = sample(m, k)
    bins = Counter(c * inv % D // G for w, c in pairs)
    last = 0
    for r in range(k - j + 1):
        # The true tail begins at the (j+r)th one counted from the end.
        L = G * 3**r
        R = D // L
        heads = defaultdict(set)
        tails = defaultdict(set)
        proj = Counter()
        for w, c in pairs:
            a = m
            while (w >> a).bit_count() < j + r:
                a -= 1
            P = constant(w % (1 << a))
            T = constant(w >> a)
            assert c == L * P + (T << a)
            heads[a].add(P)
            tails[a].add(T)
            proj[c * inv % L // G] += 1
        direct = Counter()
        level = Counter()
        tail_max = prefix_max = 0
        for a in heads:
            hp = Counter(P * inv % R for P in heads[a])
            prefix_max = max(prefix_max, max(hp.values()))
            assert max(hp.values()) <= 1 + k // 3
            tail_groups = defaultdict(Counter)
            for T in tails[a]:
                y = (T << a) * inv % D
                tail_groups[y % L // G][y // L] += 1
            for c, H in tail_groups.items():
                n = sum(H.values())
                tail_max = max(tail_max, n)
                level[c] += len(heads[a]) * n
                for v, ct in H.items():
                    for p, cp in hp.items():
                        direct[c + 3**r * ((p + v) % R)] += ct * cp
        assert level == proj and direct == bins
        energy = sum(v**9 for v in proj.values())
        assert energy * 3 ** (8 * r) >= last
        last = energy * 3 ** (8 * r)
        yield (
            m,
            k,
            h,
            j,
            r,
            len(pairs),
            len(proj),
            max(proj.values()),
            energy,
            len(heads),
            tail_max,
            prefix_max,
            max(bins.values()),
            sum(v**9 for v in bins.values()),
        )
    assert proj == bins


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    for case in CASES:
        out.writerows(rows(*case))
