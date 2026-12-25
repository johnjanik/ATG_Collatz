"""Compare pivoted, lifted nine-input correlations with their actual anchor counts."""

import csv
import sys
from collections import defaultdict
from functools import cache
from itertools import combinations
from pathlib import Path
from subprocess import check_output

from compatible_middle import constant
from scattered_bins import groups, paths
from shared_digits import parity

ROOT = Path(__file__).resolve().parents[1]
M, K, H = 22, 14, 10
BINS = (14, 194, 464)
HEADER = [
    "mask",
    "full_e12",
    "fixed",
    "survive",
    "lift",
    "same_bin",
    "profile",
    "selected",
    "ratio_e6",
]


def scans(m, k, shifts):
    data = [f"{m} {k} {len(shifts)}"]
    for row in shifts:
        assert len(row) == 8
        data.append(" ".join(map(str, row)))
    result = check_output(
        [ROOT / "build/recurring_scans"], input="\n".join(data) + "\n", text=True
    )
    lines = result.splitlines()
    assert len(lines) == len(shifts)
    for line in lines:
        fixed, live, *hist = map(int, line.split())
        assert (
            len(hist) == 9 * m + 1
            and sum(hist) == 1 << m
            and live <= fixed <= hist[9 * k]
        )
        yield fixed, live, hist


@cache
def examples():
    m, k, h = M, K, H
    d = 3**k
    a = 1 << (m + h)
    Q = 1 << m
    inv = pow(-d, -1, Q)
    _, _, _, G, _, families = groups(m, k, h)
    source = families[5, 0]
    bins = defaultdict(dict)
    for word, y in source.items():
        z, nu = divmod(y, G)
        assert nu not in bins[z]
        bins[z][nu] = word
    labels = sorted(set.intersection(*(set(bins[z]) for z in BINS)))
    assert len(labels) == 12
    chosen = {z for z, col in bins.items() if len(col) >= 17}
    assert len(chosen) == 32
    points = {}
    for word, c in paths(m, k):
        u = c * inv % Q
        y = c * pow(a, -1, d) % d
        assert u not in points and parity(u, m) == word
        points[u] = word, c, y // G, y % G
    all_data = []
    for indices in combinations(range(12), 9):
        vals = [labels[i] for i in indices]
        gaps = tuple(v - vals[0] for v in vals[1:])
        mask = sum(1 << i for i in indices)
        lifts = set()
        for z in BINS:
            col = bins[z]
            row = [col[t] for t in vals]
            assert all(w % 32 == row[0] % 32 for w in row)
            lifts.add(tuple(constant(w) - constant(row[0]) for w in row[1:]))
        assert len(lifts) == 1
        lift = lifts.pop()
        shifts = tuple((a * g - l) // d for g, l in zip(gaps, lift, strict=True))
        assert all(
            d * t + l == a * g for g, l, t in zip(gaps, lift, shifts, strict=True)
        )
        counts = [0] * 5
        hits = []
        for u, root in points.items():
            if (u + shifts[0]) % Q not in points:
                continue
            partners = [points.get((u + t) % Q) for t in shifts]
            if None in partners:
                continue
            counts[0] += 1
            if tuple(c - root[1] for _, c, _, _ in partners) != lift:
                continue
            counts[1] += 1
            if any(z != root[2] for _, _, z, _ in partners):
                continue
            assert tuple(nu - root[3] for _, _, _, nu in partners) == gaps
            counts[2] += 1
            if any(w not in source for w, *_ in [root, *partners]):
                continue
            counts[3] += 1
            if root[2] in chosen:
                counts[4] += 1
                hits.append(root[2])
        assert sorted(hits) == list(BINS)
        all_data.append((mask, shifts, counts))
    return all_data


def rows():
    data = examples()
    q = 1 << M
    weights = [1263**j * 737 ** (9 * M - j) for j in range(9 * M + 1)]
    den = q * 1000 ** (9 * M)
    results = scans(M, K, [s for _, s, _ in data])
    for (mask, _, counts), (fixed, live, hist) in zip(data, results, strict=True):
        assert counts[0] == live
        value = sum(a * b for a, b in zip(weights, hist, strict=True))
        ratio = value * 10**6 // (weights[9 * K] * counts[-1])
        yield (mask, value * 10**12 // den, fixed, *counts, ratio)


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    out.writerows(rows())
