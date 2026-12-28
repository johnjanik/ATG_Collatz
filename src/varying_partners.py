"""Find actual root-preserving replacements in the reduced terminal graphs."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
import sys

from matched_carries import LINES, catalog, line, reading, times
from quotient_faces import LENGTHS, bins, by_face, seen, trie

HEADER = ('line', 'withheld', 'different_bin', 'different_pool',
          'flip', 'flip_shared', 'flip_forced', 'flip_disjoint',
          'four', 'four_shared', 'four_forced', 'four_disjoint')


def alternatives(ids, freq, past, paths, words, j, x, y):
    """Return ordered alternatives by digit choice on the two observed pasts."""
    cells = [set() for _ in range(4)]
    assert not paths[x][j][0] and paths[y][j][0]
    def candidates(a, opposite):
        return [u for u in ids if u not in (x, y) and past[u][:j] == past[a][:j]
                and freq[abs(u-opposite)] == 1]
    for u, v in product(candidates(x, y), candidates(y, x)):
        if u == v or freq[abs(u-v)] != 1:
            continue
        keys = (x, y, u, v)
        if len({w for a in keys for w in words[a]}) < 12:
            continue
        if len({abs(a-b) for a, b in combinations(keys, 2)}) < 6:
            continue
        idx = 2*bool(paths[u][j][0])+bool(paths[v][j][0])
        cells[idx].add((u, v))
    return cells


def classify(first, second, different):
    common, disjoint, both = [], [], []
    for left, right in zip(first, second):
        both.append(bool(left and right))
        common.append(bool(left & right))
        disjoint.append(any(a != c and a != d and b != c and b != d
                            for a, b in left for c, d in right))
    return (True, different, both[2], common[2], both[2] and not common[2], disjoint[2],
            all(both), all(common), all(both) and not all(common), all(disjoint))


def matrix(groups, labels, indices):
    """Ordered face-pair law, factored by partner set, with every face in the denominator."""
    by_tail = defaultdict(Counter)
    for k in indices:
        for f in groups[k][1]:
            by_tail[f % 900][k, labels[f]] += 1
    weights = Counter()
    for items, count in Counter(tuple(row.items()) for row in by_tail.values()).items():
        masses = [(k, z, w*groups[k][0]) for (k, z), w in items]
        total = sum(v for _, _, v in masses)
        for k, z, s in masses:
            for l, z2, t in masses:
                if z != z2:
                    weights[k, l] += count*s*t/total
    return weights


def measure(idx, example, pool):
    words, graph = line(example, pool)
    labels = bins(example[0])
    pi = example[2].index(1)
    past = {u: times(y[pi]) for u, y in words.items()}
    n = sum(map(len, graph.values()))
    totals = {l: [F(0)]*(len(HEADER)-2) for l in LENGTHS}
    for i, row in graph.items():
        den = lcm(*(mask.bit_count() for mask in row.values()))
        wt = {a: den//mask.bit_count() for a, mask in row.items()}
        paths = {u: tuple((o, d) for _, o, d in reading(
            words[i][pi], words[u][pi], 1 if u > i else -1, abs(u-i)))[:12] for u in row}
        for sign in (1, -1):
            groups, relevant, marks = [], defaultdict(list), defaultdict(dict)
            for ids, faces in by_face(row, sign, i):
                k = len(groups)
                freq = Counter(b-a for a, b in combinations(ids, 2))
                unit = F(1, 12*n*den*len(row)*sum(wt[a] for a in ids))
                groups.append((unit, faces, ids, freq))
                for a, b in combinations(ids, 2):
                    if freq[b-a] == 1:
                        relevant[a, b, len(ids)].append(k)
                choices = {}
                trie({u: past[u] for u in ids}, wt, choices)
                details = {}
                for p, (_, options) in choices.items():
                    j = len(p)
                    s = sign*(-1)**past[i][j] % 3
                    c, = {(paths[u][j][1]-paths[u][j][0]) % 3 for u in options}
                    details[p] = c, options, {(0, (c+s) % 3), (s, c)}
                for length in LENGTHS:
                    for ref, nodes in seen(paths, details, length, wt).items():
                        for j, opts in nodes.items():
                            for x, y in product(opts, repeat=2):
                                if not opts[x][0] and opts[y][0] and freq[abs(x-y)] == 1:
                                    marks[length, ref, j, x, y, len(ids)][k] = opts[x][1]*opts[y][1]
            matrices, grids, flags = {}, {}, {}
            for (length, ref, j, x, y, size), ratios in marks.items():
                indices = tuple(relevant[min(x, y), max(x, y), size])
                if indices not in matrices:
                    matrices[indices] = matrix(groups, labels, indices)
                for (k, l), coeff in matrices[indices].items():
                    if k not in ratios or l not in ratios:
                        continue
                    tag = min(k, l), max(k, l), j, x, y
                    if tag not in flags:
                        for z in (k, l):
                            if (z, j, x, y) not in grids:
                                grids[z, j, x, y] = alternatives(
                                    *groups[z][2:], past, paths, words, j, x, y)
                        flags[tag] = classify(grids[k, j, x, y], grids[l, j, x, y], k != l)
                    value = coeff*wt[x]*wt[y]*ratios[k]*ratios[l]
                    for r, hit in enumerate(flags[tag]):
                        if hit:
                            totals[length][r] += value
    for length, values in totals.items():
        yield (idx, length, *(round(x*10**12) for x in values))


if __name__ == '__main__':
    pool = catalog()
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(HEADER)
    for idx, case in enumerate(LINES, 1):
        writer.writerows(measure(idx, case, pool))
