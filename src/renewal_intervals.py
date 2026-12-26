"""Exact directed counts for one synchronized anchor and eight distinct partners.

The scans use the original profiles at reduced depth before the asymptotic
deletions. Each row keeps a specified set of the anchor's renewal cuts.
"""

import csv
import sys
from collections import Counter, defaultdict
from itertools import combinations, pairwise
from math import perm

from compatible_middle import constant
from scattered_bins import groups
from translation_stats import CASES, code

HEADER = (
    "m",
    "k",
    "h",
    "G",
    "R",
    "cut_mask",
    "anchor_pairs",
    "common_weights",
    "same_differences",
    "one_interval",
    "several_intervals",
)


def masks(k):
    """Bit i denotes the cut after 4(i+1) odd steps, with at least one left."""
    n = (k - 1) // 4
    return sorted({(1 << n) - 1, *(1 << i for i in range(n))})


def oriented_matches(classes, g, m):
    """Generate all shifts with at least nine hits, up to reversal of bins."""
    for words in classes.values():
        bins = defaultdict(dict)
        for w, y in words.items():
            bins[y // g][constant(w)] = (w, code(w, m, 4))
        occupied = sorted((z, row) for z, row in bins.items() if len(row) >= 9)
        for (_, left), (_, right) in combinations(occupied, 2):
            hist = Counter(b - a for a in left for b in right)
            for t, n in hist.items():
                if n < 9:
                    continue
                pairs = [
                    (w, right[c + t][0], record, right[c + t][1])
                    for c, (w, record) in left.items()
                    if c + t in right
                ]
                assert n == len(pairs) and t
                yield t, pairs


def counts(k, t, pairs, totals):
    # An anchor determines all the cuts in a row. Group equal records to
    # share work, then distinguish their different prefix translations.
    records = defaultdict(list)
    for w, v, r, s in pairs:
        if r == s:
            records[r].append((w, v))
    for record, anchors in records.items():
        cuts = []
        pos = 0
        for i in range((k - 1) // 4):
            pos += record[i]
            mask = (1 << pos) - 1
            v = 4 * (i + 1)
            end_factor = 3 ** (k - v)
            shifts = {}
            for w, w1, _, _ in pairs:
                a, b = w & mask, w1 & mask
                if a.bit_count() == b.bit_count() == v:
                    shifts[w] = end_factor * (constant(b) - constant(a))
            cuts.append(shifts)
        base = 2 * len(anchors) * perm(len(pairs) - 1, 8)
        for subset, out in totals.items():
            out[0] += base
            tables = [row for i, row in enumerate(cuts) if (subset >> i) & 1]
            aligned = set.intersection(*(set(tab) for tab in tables))
            out[1] += 2 * len(anchors) * perm(len(aligned) - 1, 8)
            if len(aligned) < 9:
                continue

            def signature(w, tables=tables):
                return tuple(tab[w] for tab in tables)

            hist = Counter(signature(w) for w in aligned)
            for w, _ in anchors:
                key = signature(w)
                mass = 2 * perm(hist[key] - 1, 8)
                out[2] += mass
                path = (0, *key, t)
                active = sum(a != b for a, b in pairwise(path))
                assert active >= 1
                out[3 if active == 1 else 4] += mass


def rows(m, k, h):
    *_, g, R, classes = groups(m, k, h)
    totals = {mask: [0] * 5 for mask in masks(k)}
    for t, pairs in oriented_matches(classes, g, m):
        counts(k, t, pairs, totals)
    for mask, out in sorted(totals.items()):
        yield (m, k, h, g, R, mask, *out)


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    for case in CASES:
        writer.writerows(rows(*case))
