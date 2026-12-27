"""Directed dyadic loss bands on the two length-52 quotient tables."""

import csv
import sys
from collections import defaultdict

from family_frequency import graphs
from key_lists import CASES, boxes, thresholds
from rectangle_pairs import bits, families
from triple_forms import offsets

HEADER = (
    "history",
    "rows",
    "columns",
    "minimum",
    "a",
    "b",
    "extensions",
    "grid_denominator",
    "pairs",
    "faces",
    "splits",
    "first_pairs",
    "stable_pairs",
    "left_keys",
    "right_keys",
    "stable_faces",
    "stable_splits",
)


def directed(keys):
    """Yield the two graphs for an oriented band, before the split test."""
    h, a, b, lo = keys
    labels, _, _, tables = families(h, a, b, lo)
    shapes = boxes(tables)
    _, raw = graphs(list(offsets(h, labels)), tables, 1)[0][0]
    adj = thresholds(tables, raw, shapes, 2)
    bands = defaultdict(dict)
    for i, group in adj.items():
        for j in bits(group):
            common = (tables[i][1] & tables[j][1]).bit_count()
            t = (tables[i][2] & tables[j][2]).bit_count()
            x = (shapes[i][1] // t).bit_length() - 1
            y = (shapes[i][0] // (common * (common - 1) // 2)).bit_length() - 1
            bands[x, y][i, j] = shapes[i][2] & shapes[j][2]
    for label, edges in sorted(bands.items()):
        yield label, edges, raw, [a * b for a, b, _ in shapes]


def splits(edges, raw):
    """An unordered pair on each side, with the sides distinguished."""
    adj = defaultdict(int)
    for x, y in edges:
        adj[x] |= 1 << y
    index = {e: i for i, e in enumerate(edges)}
    sizes = [u.bit_count() for u in edges.values()]
    for i, mask in adj.items():
        for j in bits(raw[i] & ((1 << i) - 1)):
            common = mask & adj.get(j, 0)
            if common.bit_count() < 2:
                continue
            for k in bits(common):
                for l in bits(common & raw[k] & ((1 << k) - 1)):
                    if edges[i, k] & edges[j, l]:
                        a, b, c, d = index[i, k], index[i, l], index[j, k], index[j, l]
                        yield a, b, c, d, max(sizes[a], sizes[b], sizes[c], sizes[d])


def stable_masks(edges, groups, volumes, r, denom):
    """Parallel updates of all masks. One bit represents four orientations."""
    masks = list(edges.values())
    costs = [u.bit_count() for u in masks]
    endpoints = list(edges)
    first = None
    while True:
        once = [0] * len(masks)
        twice = [0] * len(masks)
        valid = []
        for quad in groups:
            a, b, c, d, lim = quad
            roots = masks[a] & masks[b] & masks[c] & masks[d]
            if not roots or roots.bit_count() * denom < lim:
                continue
            valid.append(quad)
            for x in (a, b, c, d):
                if r == 2:
                    twice[x] |= once[x] & roots
                once[x] |= roots
        nxt = once if r == 1 else twice
        left = defaultdict(int)
        right = defaultdict(int)
        for e, (x, y) in enumerate(endpoints):
            if 2 * nxt[e].bit_count() < costs[e]:
                nxt[e] = 0
            if nxt[e]:
                left[x] |= nxt[e]
                right[y] |= nxt[e]
        for e, (x, y) in enumerate(endpoints):
            if nxt[e] and (
                4 * left[x].bit_count() < volumes[x]
                or 4 * right[y].bit_count() < volumes[y]
            ):
                nxt[e] = 0
        n = sum(bool(v) for v in nxt)
        if first is None:
            first = n
        if nxt == masks:
            return nxt, (
                first,
                n,
                len(left),
                len(right),
                4 * sum(t.bit_count() for t in nxt),
                len(valid),
            )
        groups, masks = valid, nxt


def stable(edges, groups, volumes, r, denom):
    return stable_masks(edges, groups, volumes, r, denom)[1]


def rows():
    for case in CASES:
        for tag, edges, raw, volumes in directed(case):
            groups = list(splits(edges, raw))
            area = 4 * sum(u.bit_count() for u in edges.values())
            for r in (1, 2):
                for d in (1, 2, 4):
                    yield (
                        *case,
                        *tag,
                        r,
                        d,
                        len(edges),
                        area,
                        len(groups),
                        *stable(edges, groups, volumes, r, d),
                    )


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    for row in rows():
        out.writerow(row)
        sys.stdout.flush()
