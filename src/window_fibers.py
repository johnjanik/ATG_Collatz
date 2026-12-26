"""Count exterior data and verify the decoder on genuine common-bin nines.

The anchor is distinguished. The eight partners are unordered (multiply
the tuple and the ordered copy-pair counts by 8! for labelled partners).
This reduced-depth scan is before asymptotic deletions and renewal labels.
"""

import csv
import sys
from collections import Counter, defaultdict
from itertools import combinations
from math import comb

from compatible_middle import constant
from scattered_bins import paths

M, K, H, CAP = 20, 13, 7, 11
B = 5
PROFILE = (4, 8, 11, 13)
D = 3**K
A = 1 << (M + H)
INV = pow(A, -1, D)
G = 3**9
R = D // G
HEADER = (
    "mask",
    "words",
    "roots",
    "keys",
    "key_pairs",
    "max_fiber",
    "one_partner_keys",
    "images",
    "neighbor_bins",
    "wraps",
    "max_load",
)


def table():
    v = (D + K * D // (3 << M)) >> H
    assert G <= 2 * v + 1 < 3 * G and R == 81
    bins = defaultdict(list)
    for w, c in paths(M, K):
        if tuple((w % (1 << (B * i))).bit_count() for i in range(1, 5)) == PROFILE:
            bins[(c * INV % D) // G].append(w)
    return {z: sorted(row)[:CAP] for z, row in bins.items()}


def scan(bins, mask):
    inside = [i for i in range(4) if mask >> i & 1]
    bits = sum(((1 << B) - 1) << (B * i) for i in inside)
    factors = [(1 << (B * i)) * 3 ** (K - PROFILE[i]) for i in inside]

    def contribution(local):
        return sum(a * b for a, b in zip(factors, local))

    def bin_of(c):
        return (c * INV % D) // G

    labels = {}
    blocks = {}
    outside = {}
    completions = defaultdict(list)
    for z, row in bins.items():
        for w in row:
            loc = tuple(constant(w >> (B * i) & ((1 << B) - 1)) for i in inside)
            ext = w & ~bits
            value = constant(w) - contribution(loc)
            assert outside.setdefault(ext, value) == value
            assert bin_of(constant(w)) == z
            completions[ext].append(w)
            labels[w] = z
            blocks[w] = loc
    edges = defaultdict(set)
    hist = Counter()
    for row in bins.values():
        if len(row) < 9:
            continue
        for w in row:
            u = w & ~bits
            partners = []
            for x in row:
                if w == x:
                    continue
                diffs = tuple(b - a for a, b in zip(blocks[w], blocks[x]))
                partners.append((x & ~bits, diffs))
            assert len(set(partners)) == len(partners)
            edges[u].update(partners)
            hist.update((u, choice) for choice in combinations(sorted(partners), 8))
    assert sum(hist.values()) == sum(9 * comb(len(row), 9) for row in bins.values())
    images = neighbors = wraps = peak = 0
    for u, options in edges.items():
        loads = Counter()
        for v, diffs in options:
            for w in completions[v]:
                code = tuple(a - d for a, d in zip(blocks[w], diffs))
                base = bin_of(outside[u] + contribution(code))
                actual = labels[w]
                assert (actual - base) % R in (0, 1, R - 1)
                neighbors += actual != base
                wraps += abs(actual - base) == R - 1
                assert w & ~bits == v
                assert tuple(a - b for a, b in zip(blocks[w], code)) == diffs
                images += 1
                loads[code] += 1
        assert max(loads.values()) <= 3 * CAP
        peak = max(peak, max(loads.values()))
    return (
        mask,
        len(blocks),
        sum(hist.values()),
        len(hist),
        sum(n * (n - 1) for n in hist.values()),
        max(hist.values()),
        sum(map(len, edges.values())),
        images,
        neighbors,
        wraps,
        peak,
    )


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    bins = table()
    for mask in range(1, 16):
        writer.writerow(scan(bins, mask))
