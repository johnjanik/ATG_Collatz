"""Count triples through early rectangles, using one stable table per key."""

import csv
import sys
from bisect import bisect_left
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from math import comb

from seven_returns import bits, gaps
from terminal_cores import constant, minimum

PIECES = ((4, 3, 0), (7, 5, 0), (20, 12, 20), (11, 7, 0), (10, 6, 10))
HISTORIES = (
    (3881, 7507, 1874, 8763, 8335, 3228),
    (3853, 544, 3318, 4828, 8306, 2698),
)
TESTS = (
    (6, 6, 240),
    (6, 6, 320),
    (6, 6, 440),
    (6, 6, 560),
    (6, 6, 720),
    (6, 8, 320),
    (8, 8, 320),
)
D, G, INV = 3**33, 3**25, pow(1 << 65, -1, 3**33)
N = 30
FULL = (1 << N) - 1
STRIPE = sum(1 << (N * k) for k in range(N))
HEADER = (
    "history",
    "rows",
    "columns",
    "size",
    "single_labels",
    "pair_intersections",
    "stable_minimum",
    "keys",
    "root_incidences",
    "root_one",
    "root_two",
    "root_disjoint",
    "incompatible_meet",
    "incompatible_disjoint",
    "faces",
    "face_incidences",
    "face_one",
    "face_two",
    "face_disjoint",
    "largest_family",
    "diffuse_incidences",
    "cross_6",
    "cross_12",
    "cross_18",
)


@cache
def lists():
    def links(n, k, cut):
        seq = (sum(1 << j for j in s) for s in combinations(range(n), k))
        return sorted(constant(w) for w in seq if minimum(w, n) == cut)

    a = tuple(links(*p) for p in PIECES)
    assert tuple(map(len, a)) == (2, 7, 11433, 30, 30)
    return a


def stable(t, a, b):
    """Tail rows per column and columns per row. The 20-bit piece is fixed."""
    while t.bit_count() >= a * b:
        old = t
        for i in range(N):
            mask = STRIPE << i
            if (mask & t).bit_count() < a:
                t &= ~mask
        for i in range(N):
            mask = FULL << (N * i)
            if (mask & t).bit_count() < b:
                t &= ~mask
        if old == t:
            return t
    return 0


@cache
def columns(h):
    _, y, p, r, c = lists()
    history = HISTORIES[h - 1]
    assert set.intersection(*[{u - p[i] for u in p} for i in history]) == {0}
    phases = sorted((INV * (s << 11) * 3**13 % D, i) for i, s in enumerate(p))
    center = INV * (p[history[0]] << 11) * 3**13 % D
    delta = [
        ((INV * ((p[i] - p[history[0]]) << 11) * 3**13 + D // 2) % D) - D // 2
        for i in history
    ]
    focus = [
        (center + INV * ((v * 3**6 + w * 2**11) << 31)) % G for v, w in product(r, c)
    ]
    base = sum(1 << k for k, s in enumerate(focus) if -min(delta) <= s < G - max(delta))
    # Five copies of the sorted circle implement the signed interval search.
    search = [(u + j * D, i) for j in range(-2, 3) for u, i in phases]
    short = min(a for a, b, n in TESTS)
    wide = min(b for a, b, n in TESTS)
    by_label = {}
    for (dy, axis), (dr, xs), (dc, ys) in product(
        gaps(y, 2), gaps(r, short), gaps(c, wide)
    ):
        t = base & sum(ys << (N * i) for i in bits(xs))
        if t.bit_count() < short * wide:
            continue
        shift = INV * ((dy << 4) * G + ((dr * 3**6 + (dc << 11)) << 31)) % D
        start = center - shift
        lo = bisect_left(search, (start + max(delta) - G + 1, -1))
        hi = bisect_left(search, (start + min(delta) + G, -1))
        for u, i in search[lo:hi]:
            if i in history and not (dy or dr or dc):
                continue
            d = u - start
            raw = sum(1 << k for k in bits(t) if 0 <= d + focus[k] < G)
            if raw.bit_count() >= short * wide:
                by_label[dy, i, dr, dc] = axis, raw
    return by_label


def families(h, a, b, size):
    @cache
    def prune(t):
        return stable(t, a, b)

    labels = []
    for u, (axis, t) in sorted(columns(h).items()):
        s = prune(t)
        if 2 * axis.bit_count() * s.bit_count() >= size:
            labels.append((u, axis, s))
    out = [set() for _ in labels]
    edges = {}
    for i, j in combinations(range(len(labels)), 2):
        _, ys, t = labels[i]
        _, zs, w = labels[j]
        v = ys & zs
        if v.bit_count() < 2:
            continue
        m = 2 * v.bit_count()
        if m * (t & w).bit_count() < size:
            continue
        s = prune(t & w)
        if m * s.bit_count() >= size:
            out[i].add(j)
            edges[i, j] = s
    count = 0
    keys = []
    for (i, j), s in edges.items():
        for k in sorted(out[i] & out[j]):
            axis = labels[i][1] & labels[j][1] & labels[k][1]
            n = 2 * axis.bit_count()
            t = s & edges[i, k] & edges[j, k]
            if n < 4 or n * t.bit_count() < size:
                continue
            count += 1
            t = prune(t)
            if n * t.bit_count() >= size:
                keys.append(((i, j, k), axis, t))
    return (
        [u for u, _, _ in labels],
        count,
        len(keys),
        [x for x in keys if 2 * x[1].bit_count() * x[2].bit_count() < 2 * size],
    )


def pairs(triples):
    vertices = Counter()
    edges = Counter()
    for t in triples:
        vertices.update(t)
        edges.update(combinations(t, 2))
    two = sum(comb(v, 2) for v in edges.values())
    one = sum(comb(v, 2) for v in vertices.values()) - 2 * two
    zero = comb(len(triples), 2) - one - two
    return one, two, zero


def diffuse(triples):
    # At most a sixth of the family through each of the three extra words.
    m = Counter(x for t in triples for x in t)
    return sum(6 * max(m[x] for x in t) <= len(triples) for t in triples)


def small_differences(h, labels, keys):
    """For each triple, masks of disjoint partners with a small cross difference."""
    p = lists()[2]
    center = p[HISTORIES[h - 1][0]]

    def part(n):
        n = abs(n)
        if n:
            n //= n & -n
            while n % 3 == 0:
                n //= 3
        return n

    coords = []
    for dy, i, dr, dc in labels:
        d = (dy << 4) * G + ((p[i] - center) << 11) * 3**13
        d += (dr * 3**6 + (dc << 11)) << 31
        v = (INV * d + D // 2) % D - D // 2
        assert abs(v) < G
        coords.append((d, v))
    # Encode each extra word by the set of all triples that use it.
    hits = [0] * len(labels)
    for i, (t, _, _) in enumerate(keys):
        for x in t:
            hits[x] |= 1 << i
    masks = {t: [] for t, _, _ in keys}
    for limit in (64, 4096, 262144):
        nearby = [0] * len(labels)
        for i, (d, v) in enumerate(coords):
            for j, (e, w) in enumerate(coords):
                if min(part(d - e), part(v - w)) <= limit:
                    nearby[i] |= hits[j]
        for t, values in masks.items():
            x, y, z = t
            other = nearby[x] | nearby[y] | nearby[z]
            values.append(other & ~(hits[x] | hits[y] | hits[z]))
    return {t: (1 << i, *masks[t]) for i, (t, _, _) in enumerate(keys)}


def evaluate(h, a, b, size):
    singles, ready, stable_minimum, keys = families(h, a, b, size)
    cross_masks = small_differences(h, singles, keys)
    by_tail = defaultdict(list)
    for triple, axis, t in keys:
        for k in bits(t):
            by_tail[k].append((triple, axis))
    total = Counter()
    maximum = 0
    for k, entries in by_tail.items():
        for y in range(7):
            root = [(t, v) for t, v in entries if v >> y & 1]
            if not root:
                continue
            one, two, zero = pairs([t for t, v in root])
            total["r"] += len(root)
            total["r1"] += one
            total["r2"] += two
            total["r0"] += zero
            # Intersections consisting only of the root cannot share a rectangle.
            groups = defaultdict(list)
            for t, v in root:
                groups[v].append(t)
            singles_by_mask = {u: pairs(r) for u, r in groups.items()}
            for u, v in combinations(groups, 2):
                if (u & v).bit_count() != 1:
                    continue
                cross = pairs(groups[u] + groups[v])
                i, j, k0 = (
                    x - y1 - y2
                    for x, y1, y2 in zip(cross, singles_by_mask[u], singles_by_mask[v])
                )
                total["m"] += i + j
                total["z"] += k0
            for z in range(7):
                if z == y:
                    continue
                seq = [t for t, v in root if v >> z & 1]
                if not seq:
                    continue
                maximum = max(maximum, len(seq))
                total["diffuse"] += diffuse(seq)
                selected = sum(cross_masks[t][0] for t in seq)
                for t in seq:
                    _, u1, u2, u3 = cross_masks[t]
                    total["x1"] += (selected & u1).bit_count()
                    total["x2"] += (selected & u2).bit_count()
                    total["x3"] += (selected & u3).bit_count()
                total["f"] += 1
                total["d"] += len(seq)
                for j, x in enumerate(pairs(seq)):
                    total[j] += x
    row = [total[k] for k in ("r", "r1", "r2", "r0", "m", "z", "f", "d", 0, 1, 2)]
    return [
        h,
        a,
        b,
        size,
        len(singles),
        ready,
        stable_minimum,
        len(keys),
        *(2 * x for x in row),
        maximum,
        2 * total["diffuse"],
        # Two first-axis orientations cancel the double counting of partners.
        total["x1"],
        total["x2"],
        total["x3"],
    ]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    for h, (a, b, n) in product(range(1, len(HISTORIES) + 1), TESTS):
        writer.writerow(evaluate(h, a, b, n))
        sys.stdout.flush()
