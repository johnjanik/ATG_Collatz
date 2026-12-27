"""Six matchings between the private triples in directed stable bands."""

import csv
import sys
from collections import Counter
from functools import cache
from itertools import permutations

from key_lists import CASES
from rectangle_pairs import families, lists
from stable_bands import directed, splits, stable_masks
from triple_forms import offsets

PERMS = tuple(permutations(range(3)))
HEADER = (
    "history",
    "rows",
    "columns",
    "minimum",
    "a",
    "b",
    "extensions",
    "grid_denominator",
    "matching",
    "pairs",
    "signatures",
    "maximum",
    "repeated_pairs",
    "other_witnesses",
    "repeated_roots",
    "both_degrees_two",
    "all_repeated",
    "all_repeated_roots",
)


def signatures(case):
    labels, _, _, tables = families(*case)
    order = list(offsets(case[0], labels))
    p = lists()[2]
    triples = [tuple(sorted(tr, key=order.__getitem__)) for tr, *_ in tables]

    @cache
    def delta(i, j):
        y, u, r, c = labels[i]
        yy, v, s, d = labels[j]
        return yy - y, p[v] - p[u], s - r, d - c

    def get(left, right, perm):
        a, b = triples[left], triples[right]
        return tuple(delta(a[i], b[k]) for i, k in enumerate(perm))

    return get


def spectrum(live, signature):
    left = Counter(i for i, j in live)
    right = Counter(j for i, j in live)
    both = sum(left[i] >= 2 and right[j] >= 2 for i, j in live)
    joint = set(live)
    report = []
    for k, perm in enumerate(PERMS):
        keys = {e: signature(*e, perm) for e in live}
        freq = Counter(keys.values())
        repeat = {e for e, key in keys.items() if freq[key] > 1}
        joint.intersection_update(repeat)
        report.append(
            (
                k,
                len(live),
                len(freq),
                max(freq.values(), default=0),
                len(repeat),
                sum(c * (c - 1) for c in freq.values()),
                sum(live[e] for e in repeat),
            )
        )
    tail = (both, len(joint), sum(live[e] for e in joint))
    for row in report:
        yield *row, *tail


def rows():
    for case in CASES:
        signature = signatures(case)
        for band, edges, raw, volumes in directed(case):
            groups = list(splits(edges, raw))
            for r in (1, 2):
                for d in (1, 2, 4):
                    masks, summary = stable_masks(edges, groups, volumes, r, d)
                    live = {
                        e: 4 * m.bit_count()
                        for e, m in zip(edges, masks, strict=True)
                        if m
                    }
                    assert (len(live), sum(live.values())) == (summary[1], summary[4])
                    for row in spectrum(live, signature):
                        yield *case, *band, r, d, *row


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    for row in rows():
        out.writerow(row)
        sys.stdout.flush()
