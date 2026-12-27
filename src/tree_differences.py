"""Weighted support and integer differences of full trees on three terminal lines."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
import sys

from rank_trees import (LENGTHS, LEVELS, LINES, catalog, fold, histogram, line,
                        reading, times, trie)

HEADER = ('line', 'length', 'tenths', 'leaf_one', 'base_two', 'leaf_two',
          'packed_two', 'parallelogram_two', 'quadruples', 'top_five_16', 'energy_256')


def marked_sets(choices, paths, sign, anchor):
    """Jointly test both prefixes and the realized reference cell."""
    for length in LENGTHS:
        masses = defaultdict(Counter)
        details = {}
        for p, (w, ids) in choices.items():
            j = len(p)
            a = max(0, j+1-length)
            s = sign*(-1)**anchor[j] % 3
            c, = {(paths[z][j][1]-paths[z][j][0]) % 3 for z in ids}
            masses[j, p[:a]][c] += w
            good = {z for z, y in paths.items() if y[j] in ((0, (c+s) % 3), (s, c))}
            details[p] = a, c, good
        marks = defaultdict(lambda: defaultdict(set))
        for p, (a, c, good) in details.items():
            if not good:
                continue
            m = masses[len(p), p[:a]]
            size = Counter(y[:a] for y in paths.values())
            hits = Counter(paths[z][:a] for z in good)
            for e in LEVELS:
                if 10*m[c] >= (10-e)*sum(m.values()):
                    for z in good:
                        k = paths[z][:a]
                        if 10*hits[k] >= (10-e)*size[k]:
                            marks[e][z].add(p)
        for e, by_ref in marks.items():
            for nodes, count in Counter(map(frozenset, by_ref.values())).items():
                yield (length, e), nodes, count


def census(tree, choices, path, wt, marks):
    """Join two opposite-digit pairs with identical second split rank."""
    one, two, parallelogram = set(), set(), set()
    quads = set()
    for p in marks:
        one.update(choices[p][1])
    for u, v in combinations(marks, 2):
        if len(u) != len(v):
            continue
        j = next(k for k in range(len(u)) if u[k] != v[k])
        if u[:j] not in marks or (u[j]-v[j]) % 2 == 0:
            continue
        parts = [[a for a in choices[z][1] if path[a][len(z)] % 2 == bit]
                 for z in (u, v) for bit in (0, 1)]
        for quad in product(*parts):
            quads.add(tuple(sorted(quad)))
            two.update(quad)
    _, cap, packed = fold(tree, marks)
    mass = sum(w for t, w in packed.items() if t.bit_count() == 2)
    assert mass == sum(w for t, w in cap.items() if t.bit_count() == 2)
    assert bool(mass) == bool(two)
    for a, b, c, d in quads:
        if a+d == b+c:
            parallelogram.update((a, b, c, d))
    weight = lambda group: sum(wt[a] for a in group)
    return (weight(one), cap[0]*bool(two), weight(two), mass, weight(parallelogram)), quads


def spectrum(quads):
    """Extrema over all ordered pairs of trees, including different roots."""
    top, energy = 0, 0
    for left, right in product(quads, repeat=2):
        hist = Counter(a-b for a, b in product(left, right))
        top = max(top, sum(sorted(hist.values(), reverse=True)[:5]))
        energy = max(energy, sum(x*x for x in hist.values()))
    return top, energy


def summaries(idx, example, pool):
    words, graph = line(example, pool)
    pi = example[2].index(1)
    path = {u: times(triple[pi]) for u, triple in words.items()}
    n = sum(map(len, graph.values()))
    totals = defaultdict(lambda: [F(0)]*5)
    quads = defaultdict(set)
    for i, row in graph.items():
        den = lcm(*(bits.bit_count() for bits in row.values()))
        wt = {a: den//bits.bit_count() for a, bits in row.items()}
        paths = {a: tuple((o, d) for _, o, d in
                          reading(words[i][pi], words[a][pi], 1 if a > i else -1, abs(a-i)))
                 for a in row}
        for sign in (1, -1):
            ids = [a for a in row if (a-i)*sign > 0]
            if len(ids) < 2:
                continue
            for mask, mult in histogram([(0, row[u]) for u in ids]).items():
                group = {a: path[a] for j, a in enumerate(ids) if mask >> j & 1}
                if len(group) < 2:
                    continue
                choices, cache = {}, {}
                tree = trie(group, wt, choices)
                unit = F(mult, n*len(row)*den)
                for t, marks, repeat in marked_sets(choices, paths, sign, path[i]):
                    if marks not in cache:
                        cache[marks] = census(tree, choices, path, wt, marks)
                    values, leaves = cache[marks]
                    for j, value in enumerate(values):
                        totals[t][j] += value*unit*repeat
                    # Actual g divided by the common factor 3^13.
                    quads[t].update(tuple(sorted(abs(a-i) for a in quad)) for quad in leaves)
    for t in product(LENGTHS, LEVELS):
        yield (idx, *t, *(round(x*10**9) for x in totals[t]), len(quads[t]), *spectrum(quads[t]))


if __name__ == '__main__':
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(HEADER)
    pool = catalog()
    for idx, example in enumerate(LINES, 1):
        writer.writerows(summaries(idx, example, pool))
