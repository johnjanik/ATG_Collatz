"""Count exact multiword relations by joining values of forms on two triples."""

import csv
import sys
from collections import Counter, defaultdict
from itertools import product

from rectangle_pairs import HISTORIES, INV, TESTS, D, G, families, lists

LIMITS = (1, 2, 3)
HEADER = (
    "history",
    "rows",
    "columns",
    "minimum",
    "height",
    "disjoint",
    "related_roots",
    "related_faces",
    "two_two",
    "two_three",
    "three_three",
    "unbalanced",
    "plane_two",
    "plane_three",
    "line",
    "point",
    "link_equal",
    "proper_multiple",
    "single_cross",
)


def offsets(h, labels):
    p = lists()[2]
    ref = p[HISTORIES[h - 1][0]]
    for dy, i, dr, dc in labels:
        z = (dy << 4) * G + ((p[i] - ref) << 11) * 3**13
        z += (dr * 3**6 + (dc << 11)) << 31
        gap = (INV * z + D // 2) % D - D // 2
        assert abs(gap) < G
        yield gap, z


def dot(a, x):
    i, j, k = a
    return i * x[0] + j * x[1] + k * x[2]


def dimension(vectors):
    a = vectors[0]
    for b in vectors[1:]:
        v = tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3))
        if any(v):
            return 3 if any(dot(u, v) for u in vectors) else 2
    return 1


def prepare(h, a, b, n):
    labels, _, _, keys = families(h, a, b, n)
    coords = list(offsets(h, labels))
    blocks = []
    for triple, y, tail in keys:
        gaps, links = zip(*sorted(coords[i] for i in triple))
        blocks.append((sum(1 << i for i in triple), y, tail, gaps, links))
    return blocks


def count(blocks, height):
    vectors = [
        u for u in product(range(-height, height + 1), repeat=3) if u.count(0) <= 1
    ]
    lookup = defaultdict(list)
    c = Counter()
    # Every form value encountered here is smaller than D/2 in magnitude.
    assert 6 * height * G < D
    for i, (labels, y, cells, gaps, links) in enumerate(blocks):
        matches = defaultdict(list)
        current = []
        for u in vectors:
            w = dot(u, gaps)
            for j, v in lookup.get(w, ()):
                x, y2, t, _, _ = blocks[j]
                if not (x & labels) and (y & y2) and (cells & t):
                    matches[j].append((u, v))
            current.append((w, u))
        for w, u in current:
            lookup[w].append((i, u))
        for j, pairs in matches.items():
            _, y2, t, old_gaps, old_links = blocks[j]
            d = (y & y2).bit_count()
            roots = 2 * d * (cells & t).bit_count()
            c["related_roots"] += roots
            if d == 1:
                continue
            mass = roots * (d - 1)
            c["related_faces"] += mass
            shapes = {u.count(0) + v.count(0) for u, v in pairs}
            for k in shapes:
                c[("three_three", "two_three", "two_two")[k]] += mass
            jumps = {dot(u, links) - dot(v, old_links) for u, v in pairs}
            assert all(w % D == 0 for w in jumps)
            if 0 in jumps:
                c["link_equal"] += mass
            if any(jumps):
                c["proper_multiple"] += mass
            if set(gaps) & set(old_gaps):
                c["single_cross"] += mass
            if any(u != v for u, v in pairs):
                c["unbalanced"] += mass
            else:
                r = dimension([u for u, v in pairs])
                key = (
                    ("plane_two" if 2 in shapes else "plane_three")
                    if r == 1
                    else ("line" if r == 2 else "point")
                )
                c[key] += mass
    assert (
        sum(c[k] for k in ("unbalanced", "plane_two", "plane_three", "line", "point"))
        == c["related_faces"]
    )
    return c


def rows():
    for h in (1, 2):
        for a, b, n in TESTS:
            blocks = prepare(h, a, b, n)
            disjoint = 0
            for i, (x, y, t, _, _) in enumerate(blocks):
                for xx, yy, tt, _, _ in blocks[:i]:
                    if not x & xx:
                        d = (y & yy).bit_count()
                        if d >= 2:
                            disjoint += 2 * d * (d - 1) * (t & tt).bit_count()
            for height in LIMITS:
                c = count(blocks, height)
                yield [h, a, b, n, height, disjoint, *(c[k] for k in HEADER[6:])]


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    for row in rows():
        out.writerow(row)
        sys.stdout.flush()
