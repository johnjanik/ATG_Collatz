"""Count coverage for each first pair by fixed triples and two-by-two splits."""

import csv
import sys
from collections import Counter, defaultdict
from itertools import combinations

from family_frequency import graphs
from rectangle_pairs import bits, families
from triple_forms import offsets

# h, row and column quotas, lower endpoint
CASES = (
    (1, 6, 6, 320),
    (1, 6, 6, 440),
    (1, 6, 6, 560),
    (1, 6, 6, 720),
    (1, 6, 8, 320),
    (1, 8, 8, 320),
    (2, 6, 6, 240),
    (2, 6, 6, 320),
    (2, 6, 6, 440),
)
HEADER = (
    "history",
    "rows",
    "columns",
    "minimum",
    "height",
    "rank",
    "denominator",
    "pairs",
    "extended",
    "union_full",
    "one_full",
    "one_half",
    "both_half",
    "pair_faces",
    "union_faces",
    "best_faces",
    "lists",
    "list_faces",
)


def stable_lists(roots, limits):
    """Compute (14)-(16) at one first key, with explicit integer thresholds.

    A key of roots is a nonempty ordered tuple of partners. Its values
    are (early choice, terminal cell) pairs. Include all subsequences.
    limits[k] = (total, minimum per cell, minimum per early choice).
    The finite graph experiment below uses raw common supports separately.
    """
    out = {}
    for seq in sorted(roots, key=len):
        k = len(seq)
        if not k:
            raise ValueError("Partner list must be nonempty")
        total, per_cell, per_early = limits[k]
        active = set(roots[seq])
        if k > 1:
            for i in range(k):
                active.intersection_update(out[seq[:i] + seq[i + 1 :]])
        while active and len(active) >= total:
            early = Counter(x for x, _ in active)
            cells = Counter(t for _, t in active)
            keep = {
                (x, t)
                for x, t in active
                if cells[t] >= per_cell and early[x] >= per_early
            }
            if len(keep) == len(active):
                break
            active = keep
        out[seq] = active if len(active) >= total else set()
    return out


def boxes(keys):
    # Each bit is a terminal choice and unordered pair on axis two.
    planes = list(combinations(range(7), 2))
    masks = []
    for _, levels, cells in keys:
        mask = sum(
            cells << (900 * i)
            for i, (a, b) in enumerate(planes)
            if (1 << a) & levels and (1 << b) & levels
        )
        k = levels.bit_count()
        masks.append((k * (k - 1) // 2, cells.bit_count(), mask))
    return masks


def thresholds(keys, graph, masks, d):
    adj = defaultdict(int)
    for i, neighbors in enumerate(graph) if isinstance(graph, list) else graph.items():
        _, y, z = keys[i]
        a, b, _ = masks[i]
        for k in bits(neighbors & ((1 << i) - 1)):
            _, y2, z2 = keys[k]
            c = (y & y2).bit_count()
            if c < 2 or not z & z2:
                continue
            g, h, _ = masks[k]
            if (d * (c * (c - 1) // 2)) ** 2 < a * g:
                continue
            if (d * (z & z2).bit_count()) ** 2 < b * h:
                continue
            adj[i] |= 1 << k
            adj[k] |= 1 << i
    return adj


def analyze(keys, masks, adj, counts):
    for i, neighbors in adj.items():
        for k in bits(neighbors & ((1 << i) - 1)):
            m = masks[i][2] & masks[k][2]
            area = m.bit_count()
            levels = keys[i][1] & keys[k][1]
            cells = keys[i][2] & keys[k][2]
            a = levels.bit_count()
            b = cells.bit_count()
            best = covered = both = 0
            for t in bits(neighbors & adj[k]):
                triple = m & masks[t][2]
                if not triple:
                    continue
                r = triple.bit_count()
                covered |= triple
                best = max(best, r)
                if 4 * r >= area:
                    u = (levels & keys[t][1]).bit_count()
                    v = (cells & keys[t][2]).bit_count()
                    both |= 2 * u * (u - 1) >= a * (a - 1) and 2 * v >= b
                if t < k:
                    counts[9] += 1
                    counts[10] += 4 * r
            counts[0] += 1
            counts[1] += bool(covered)
            counts[2] += covered == m
            counts[3] += best == area
            counts[4] += 2 * best >= area
            counts[5] += both
            counts[6] += 4 * area
            counts[7] += 4 * covered.bit_count()
            counts[8] += 4 * best


def rows():
    for h, a, b, lo in CASES:
        labels, _, _, keys = families(h, a, b, lo)
        masks = boxes(keys)
        coords = list(offsets(h, labels))
        for height in (1, 2, 3):
            grouped = graphs(coords, keys, height)
            for j, color in enumerate(grouped):
                for d in (1, 2, 4):
                    counts = [0] * 11
                    for _, graph in color:
                        adj = thresholds(keys, graph, masks, d)
                        analyze(keys, masks, adj, counts)
                    yield h, a, b, lo, height, j, d, *counts


GRID_HEADER = HEADER[:7] + (
    "pairs",
    "splits",
    "both_diagonals",
    "neither_diagonal",
    "rooted_area",
    "extended",
    "union_full",
    "one_full",
    "union_faces",
    "best_faces",
    "half_once",
    "half_stable",
    "stable_faces",
    "stable_splits",
)


def peel_grids(sizes, splits):
    """One split per retained root, half of each pair's initial roots.

    Every split of active edges supports its entire original intersection.
    Its own presence witnesses survival at those roots for all four edges.
    """
    live = set(range(len(sizes)))
    first = None
    while True:
        support = [0] * len(sizes)
        keep = []
        for quad, region in splits:
            if all(x in live for x in quad):
                keep.append((quad, region))
                for x in quad:
                    support[x] |= region
        nxt = {x for x in live if 2 * support[x].bit_count() >= sizes[x]}
        if first is None:
            first = len(nxt)
        if nxt == live:
            return (
                first,
                len(live),
                4 * sum(support[x].bit_count() for x in live),
                len(keep),
            )
        splits, live = keep, nxt


def grid_rows():
    """Count unordered 2-by-2 splits by opposite pairs, using height one."""
    for h, a, b, lo in CASES:
        labels, _, _, keys = families(h, a, b, lo)
        masks = boxes(keys)
        _, raw = graphs(list(offsets(h, labels)), keys, 1)[0][0]
        edge = thresholds(keys, raw, masks, 2)
        covered = defaultdict(int)
        best = defaultdict(int)
        pairs = sum(x.bit_count() for x in edge.values()) // 2
        area = count = neither = both = 0
        ids = {}
        regions = {}
        splits = []
        for i, ng in list(edge.items()):
            for k in bits(raw[i] & ((1 << i) - 1)):
                # i is the largest vertex and k its same-side partner.
                pool = ng & edge.get(k, 0) & ((1 << i) - 1)
                if pool.bit_count() < 2:
                    continue
                base = masks[i][2] & masks[k][2]
                if not base:
                    continue
                for u in bits(pool):
                    common = base & masks[u][2]
                    if not common:
                        continue
                    for v in bits(raw[u] & pool & ((1 << u) - 1)):
                        four = common & masks[v][2]
                        if not four:
                            continue
                        n = four.bit_count()
                        count += 1
                        area += 4 * n
                        diagonals = ((ng >> k) & 1) + ((edge[u] >> v) & 1)
                        both += diagonals == 2
                        neither += diagonals == 0
                        quad = []
                        for s in (i, k):
                            for t in (u, v):
                                e = (min(s, t), max(s, t))
                                quad.append(ids.setdefault(e, len(ids)))
                                covered[e] |= four
                                best[e] = max(best[e], n)
                        splits.append((tuple(quad), regions.setdefault(four, four)))
        full = one = 0
        sizes = [(masks[i][2] & masks[k][2]).bit_count() for i, k in ids]
        for (i, k), c in covered.items():
            base = masks[i][2] & masks[k][2]
            full += c == base
            one += best[i, k] == base.bit_count()
        yield (
            h,
            a,
            b,
            lo,
            1,
            0,
            2,
            pairs,
            count,
            both,
            neither,
            area,
            len(covered),
            full,
            one,
            4 * sum(x.bit_count() for x in covered.values()),
            4 * sum(best.values()),
            *peel_grids(sizes, splits),
        )


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if sys.argv[1:] == ["--grids"]:
        writer.writerow(GRID_HEADER)
        writer.writerows(grid_rows())
    elif len(sys.argv) == 1:
        writer.writerow(HEADER)
        writer.writerows(rows())
    else:
        raise SystemExit("usage: key_lists.py [--grids]")
