"""Compare pairwise survival to simultaneous survival on six fixed slots."""

import csv
import sys
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb

from seven_returns import HISTORIES, bits, stable, support

TESTS = (
    (4, 4, 32),
    (4, 8, 32),
    (4, 8, 64),
    (4, 8, 96),
    (4, 4, 64),
    (4, 4, 96),
    (4, 16, 64),
    (8, 8, 64),
)
HEADER = (
    "history",
    "row_quota",
    "column_quota",
    "minimum_size",
    "single_columns",
    "pair_edges",
    "graph_triangles",
    "common_triangles",
    "stable_keys",
    "possible_incidences",
    "stable_incidences",
    "used_sixes",
    "max_triples",
    "max_seven_degree",
    "second",
    "same_one",
    "same_two",
    "disjoint",
)


def evaluate(history, a, b, n):
    _, _, counts, _ = support(HISTORIES[history - 1][:6], a, b)
    columns = [t for t in counts if t.bit_count() >= n for _ in range(counts[t])]

    @cache
    def joint(t):
        if t.bit_count() < n:
            return 0
        u = stable(t, a, b)
        return u if u.bit_count() >= n else 0

    out = [set() for _ in columns]
    arcs = {}
    for i, j in combinations(range(len(columns)), 2):
        u = joint(columns[i] & columns[j])
        if u:
            arcs[i, j] = u
            out[i].add(j)

    triangles = common = count = possible = 0
    edges, vertices, roots = Counter(), Counter(), Counter()
    for (i, j), u in arcs.items():
        for k in out[i] & out[j]:
            triangles += 1
            p = u & arcs[i, k] & arcs[j, k]
            if p.bit_count() < n:
                continue
            common += 1
            possible += p.bit_count()
            t = joint(p)
            if not t:
                continue
            count += 1
            for s in bits(t):
                roots[s] += 1
                for x in (i, j, k):
                    vertices[s, x] += 1
                for x, y in ((i, j), (i, k), (j, k)):
                    edges[s, x, y] += 1
    joint.cache_clear()

    def pairs(d):
        return sum(comb(v, 2) for v in d.values())

    two = pairs(edges)
    one = pairs(vertices) - 2 * two
    disjoint = pairs(roots) - two - one
    assert min(one, two, disjoint) >= 0
    return [
        history,
        a,
        b,
        n,
        len(columns),
        len(arcs),
        triangles,
        common,
        count,
        possible,
        sum(roots.values()),
        len(roots),
        max(roots.values(), default=0),
        max(vertices.values(), default=0),
        sum(v * v for v in roots.values()),
        one,
        two,
        disjoint,
    ]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    for h, (a, b, n) in product((1, 2), TESTS):
        writer.writerow(evaluate(h, a, b, n))
