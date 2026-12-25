"""Exact common-prefix decomposition of the 220 recurring patterns."""

import csv
import sys
from collections import Counter
from functools import cache
from math import comb

from compatible_middle import constant
from recurring_scores import BINS, H, K, M, examples
from scattered_bins import groups
from shared_digits import parity

CUT = 6
SLOTS = 9
TILTS = (5000, 5500, 6000, 6200, 6315, 6500, 7000)
HEADER = [
    "mask",
    "prefix_ones",
    "anchors",
    "prefix_live",
    "total_126",
    "each_14",
    "survive",
    "terminal",
    "max_ones",
    "top_count",
    "tilt_numerator",
]
RATIO_HEADER = [
    "rank",
    "mask",
    "omit_a",
    "omit_b",
    "omit_c",
    "each_14",
    "survive",
    "terminal",
    "prefix_six_ppm",
    "total_126_ppm",
    "each_14_ppb",
    "through_148_e6",
    *[f"ratio_{t}_e6" for t in TILTS],
]


def common_labels():
    *_, g, _, families = groups(M, K, H)
    bins = {b: set() for b in BINS}
    for y in families[5, 0].values():
        z, label = divmod(y, g)
        if z in bins:
            bins[z].add(label)
    return sorted(set.intersection(*bins.values()))


def odd_positions(word, n):
    return [j for j in range(n) if word >> j & 1]


def before_ones_live(word, n):
    return all(3**r >= 1 << i for r, i in enumerate(odd_positions(word, n)))


def terminal_depth(m, k):
    # For two differences bounded by k*3**k/3, a binary match plus
    # this ternary modulus gives exact equality of integer links.
    r = 0
    while 3 * (1 << m) * 3**r <= 2 * k * 3**k:
        r += 1
    return r


def terminal_tag(word, n, r):
    # The last r ones. Use only their positions and powers below r.
    pos = odd_positions(word, n)
    return (
        sum((1 << i) * 3**j for j, i in enumerate(reversed(pos[-r:]))) % 3**r
        if r
        else 0
    )


def base_numerators(tilt):
    # Denominator is the weight of one input with total weight 9*K.
    # Choose a shared integer denominator for all 199 scores.
    from math import gcd

    g = gcd(tilt, 10000 - tilt)
    a, b = tilt // g, (10000 - tilt) // g
    return [a**i * b ** (SLOTS * M - i) for i in range(SLOTS * M + 1)]


@cache
def suffix_data(n):
    words = [parity(x, n) for x in range(1 << n)]
    wt = [w.bit_count() for w in words]
    return words, wt


def suffix_histogram(n, starts, count):
    # Reuse the full binary scanner on the shortened word. Its survival
    # column starts at height zero and is not used here.
    from recurring_scores import scans

    return [h for _, _, h in scans(n, count, starts)]


def tail_hits(n, offsets, target, prefix, lifts):
    # Only test candidates with the correct anchor weight.
    words, wt = suffix_data(n)
    mask = (1 << n) - 1
    matches = survived = exact = 0
    r = terminal_depth(M, K)
    for x, w in enumerate(words):
        if wt[x] != target or any(wt[(x + z) & mask] != target for z in offsets):
            continue
        matches += 1
        tail = [w] + [words[(x + z) & mask] for z in offsets]
        if any(
            not all(
                3 ** (prefix + j) >= 1 << (CUT + i)
                for j, i in enumerate(odd_positions(u, n))
            )
            for u in tail
        ):
            continue
        survived += 1
        c = [constant(u) << CUT for u in tail]
        tiny = [terminal_tag(u, n, r) << CUT for u in tail]
        same = all(a - c[0] == b for a, b in zip(c[1:], lifts, strict=True))
        tag = all(
            (a - tiny[0] - b) % 3**r == 0 for a, b in zip(tiny[1:], lifts, strict=True)
        )
        assert tag == same
        exact += same
    return matches, survived, exact


def calculate():
    labels = common_labels()
    assert len(labels) == 12
    source = examples()
    n = M - CUT
    prefix_live = Counter(
        w.bit_count()
        for w in range(1 << CUT)
        if before_ones_live(w, CUT) and 3 ** w.bit_count() >= (1 << CUT)
    )
    tables = {t: base_numerators(t) for t in TILTS}
    main = tables[6315]
    totals = {mask: [0] * (SLOTS * M + 1) for mask, _, _ in source}
    summary = {mask: [0] * 4 for mask, _, _ in source}
    high = {}
    detail = []
    for p in range(CUT + 1):
        starts = [
            tuple((z >> CUT) * 3**p % (1 << n) for z in row) for _, row, _ in source
        ]
        hist = suffix_histogram(n, starts, K - p)
        for (mask, shifts, _), offsets, counts in zip(
            source, starts, hist, strict=True
        ):
            assert all(z % (1 << CUT) == 0 for z in shifts)
            chosen = [a for i, a in enumerate(labels) if mask >> i & 1]
            lifts = [
                ((a - chosen[0]) << (M + H)) - z * 3**K
                for a, z in zip(chosen[1:], shifts, strict=True)
            ]
            assert all(3 * abs(c) <= K * 3**K for c in lifts)
            matches, survive, exact = tail_hits(n, offsets, K - p, p, lifts)
            scale = comb(CUT, p)
            top = max(i for i, c in enumerate(counts) if c)
            value = 0
            for i, c in enumerate(counts):
                j = SLOTS * p + i
                totals[mask][j] += c * scale
                value += main[j] * c * scale
            total = counts[SLOTS * (K - p)] * scale
            hits = (
                total,
                matches * scale,
                survive * prefix_live[p],
                exact * prefix_live[p],
            )
            detail.append(
                (
                    mask,
                    p,
                    (1 << n) * scale,
                    prefix_live[p],
                    *hits,
                    SLOTS * p + top,
                    counts[top] * scale,
                    value,
                )
            )
            for i, c in enumerate(hits):
                summary[mask][i] += c
            if p == CUT:
                high[mask] = value
    ratios = []
    for mask, _, checks in source:
        hist = totals[mask]
        total, fixed, live, terminal = summary[mask]
        assert sum(hist) == 1 << M and total == hist[SLOTS * K]
        assert (live, terminal) == tuple(checks[:2])
        assert checks[-1] == 3
        omit = [i for i in range(12) if not (mask >> i & 1)]
        nums = {
            t: sum(a * c for a, c in zip(values, hist, strict=True))
            for t, values in tables.items()
        }
        den = main[SLOTS * K]
        val = nums[6315]
        scores = [nums[t] * 10**6 // (3 * tables[t][SLOTS * K]) for t in TILTS]
        truncated = sum(a * c for a, c in zip(main[:149], hist[:149], strict=True))
        ratios.append(
            (
                mask,
                *omit,
                fixed,
                live,
                terminal,
                high[mask] * 10**6 // val,
                total * den * 10**6 // val,
                fixed * den * 10**9 // val,
                truncated * 10**6 // (3 * den),
                *scores,
            )
        )
    ratios.sort(key=lambda a: a[RATIO_HEADER.index("ratio_6315_e6") - 1])
    assert len(ratios) == comb(12, 9)
    ranked = [(i, *r) for i, r in enumerate(ratios, 1)]
    histograms = [(i, mask, *totals[mask]) for i, mask, *_ in ranked]
    return sorted(detail), ranked, histograms


if __name__ == "__main__":
    detail, ratios, histograms = calculate()
    weights = ["rank", "mask"] + [f"count_{i}" for i in range(SLOTS * M + 1)]
    for path, table, header in zip(
        sys.argv[1:],
        (detail, ratios, histograms),
        (HEADER, RATIO_HEADER, weights),
        strict=True,
    ):
        with open(path, "w", newline="") as stream:
            out = csv.writer(stream, lineterminator="\n")
            out.writerow(header)
            out.writerows(table)
