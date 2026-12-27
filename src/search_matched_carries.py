"""Recover the mixed example by searching extensions of the (14,38) endings."""

from bisect import bisect_right
from collections import defaultdict
from itertools import product

from matched_carries import MIXED, cells
from search_triple_carries import shared
from stride import catalog
from triple_carries import reading, times


def options(pool):
    # One coordinate shares the 13 low bits. Search the other coordinate
    # freely by a fixed shift on a short arc of the phase table.
    rev = {w: a for a, w in pool.items()}
    phases = sorted(pool)
    sequences = defaultdict(list)
    span = 156000000
    for a, w in pool.items():
        if w >> 13 != 14 or a < 3300000000:
            continue
        c = rev.get((w % 8192)+(38 << 13))
        if c is None or not a < c < a+span:
            continue
        for b in phases[bisect_right(phases, a):bisect_right(phases, c-1)]:
            sequences[b-a, c-a].append((a, b, c))
    for seq in sequences.values():
        seq.sort()
        for first in range(len(seq)-4):
            rows = [row for row in seq[first:] if row[-1]-seq[first][0] < span]
            if len(rows) >= 5:
                yield rows


def choices(pool, rows):
    past = [tuple(tuple(times(pool[x])) for x in row) for row in rows]
    for i, p in enumerate(rows):
        z = {l: [x[1:] for x in reading(pool[p[0]], pool[q[0]], 1 if l > i else -1,
                                         abs(q[0]-p[0]))] for l, q in enumerate(rows) if i != l}
        for sign in (-1, 1):
            ds = [l for l in z if (l-i)*sign > 0]
            if len(ds) < 3:
                continue
            for j in range(2, 12):
                nodes = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
                for t in ds:
                    a, b, c = past[t]
                    nodes[a[:j]][b[:j], c[:j]][z[t][j]].append(t)
                for g in nodes.values():
                    for aux, di in g.items():
                        if len(di) < 2 or len(g) < 2:
                            continue
                        (a, u), (b, w) = di.items()
                        for r in z:
                            if z[r][j] not in ((a[0], b[1]), (b[0], a[1])):
                                continue
                            lag = next((l for l in range(1, j+1) if any(
                                z[t][:j-l+1] == z[r][:j-l+1] for t in u+w)), j+1)-1
                            other = [t for d, tab in g.items() if d != aux
                                     for group in tab.values() for t in group]
                            if not lag:
                                continue
                            for x, y, k in product(u, w, other):
                                avoid = sum(all(o == oo or t == tt for (o, t), (oo, tt) in
                                                zip(z[l], z[r])) for l in [x, y, k])
                                yield (avoid, lag), [rows[l] for l in (i, r, x, y, k)], j+13


def best():
    pool = catalog()
    candidates = [q for rows in options(pool) for q in choices(pool, rows)]
    v = (1, 1, 1)
    for quality, rows, j in sorted(candidates, reverse=True):
        six = shared(rows, v, pool)
        if six:
            masks = cells(six, dict(enumerate(rows)))
            common = masks[0] & masks[1] & masks[2] & masks[3] & masks[4]
            if common:
                print('Found mixed choice at rank', j, 'on', common.bit_count(), 'common faces.')
                return six, rows[0], v, tuple(row[0]-rows[0][0] for row in rows)


if __name__ == '__main__':
    result = best()
    print(result)
    assert result == MIXED
