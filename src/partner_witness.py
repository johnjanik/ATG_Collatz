"""Two genuine three-by-three grids with disjoint choices on a fourth terminal line."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from itertools import combinations, product
import sys

from matched_carries import catalog, line, times, reading
from quotient_faces import bins, by_face, trie, seen

SIX = (102250319, 107660185, 149971214, 164264801, 186078137, 191486045)
BASE = (118945159, 131366030, 198588881)
REF = -8276361
A = (-37406340, -72900378, -3141639, -48964500, -52652511)
B = (-56214630, -67089825, -69275313, -20310813, -68728941)
CASE = (SIX, BASE, (1, 1, 1), (0, REF, *A, *B))
HEADER = ('layers', 'active', 'directed', 'degree', 'size', 'faces', 'tails',
          'mixed_tails', 'references', 'ordered_pairs', 'switch_num', 'switch_den',
          'raw_num', 'raw_den', 'weighted_num', 'weighted_den')


def assignments(freq, graph):
    """For each observed pair find a partition into two sets of alternatives."""
    def ok(rows, cols):
        return all(freq[abs(u-v)] == 1 and v in graph[u] for u, v in product(rows, cols))

    def split(x, y):
        left, right = set(A)-{x}, set(B)-{y}
        # Split each digit into two pairs, then orient each pair as row and column.
        for a, b in product(combinations(sorted(left), 2), combinations(sorted(right), 2)):
            c, d = sorted(left-set(a)), sorted(right-set(b))
            if all(any(ok((x, h[i], k[j]), (y, h[1-i], k[1-j]))
                       for i, j in product(range(2), repeat=2)) for h, k in ((a, b), (c, d))):
                return True
        return False

    for k in (1, 3):
        assert ok((A[0], A[k], B[k]), (B[0], A[k+1], B[k+1]))
    return [(x, y) for x, y in product(A, B) if split(x, y)]


def measure():
    words, graph = line(CASE, catalog())
    labels = bins(SIX)
    n = sum(map(len, graph.values()))
    row = graph[0]
    j = 2
    (ids, faces), = [(ids, fs) for ids, fs in by_face(row, -1, 0) if len(ids) == 15]
    assert set(A+B+(REF,)) <= set(ids)
    assert len(set(w for i in CASE[3] for w in words[i])) == 36
    assert len({abs(x-y) for x, y in combinations(A+B, 2)}) == 45
    freq = Counter(y-x for x, y in combinations(ids, 2))
    pairs = assignments(freq, graph)
    hits = defaultdict(Counter)
    for f in faces:
        hits[f % 900][labels[f]] += 1
    switch = sum(sum(h.values())-F(sum(v*v for v in h.values()), sum(h.values()))
                 for h in hits.values())/len(faces)

    paths = {u: tuple((o, d) for _, o, d in reading(
        words[0][0], words[u][0], 1 if u > 0 else -1, abs(u)))[:12] for u in row}
    refs = [u for u in row if paths[u][:j] == paths[REF][:j]]
    wt = {a: F(1, row[a].bit_count()) for a in row}
    past = {u: times(words[u][0]) for u in ids}
    assert all(past[a][:j] == [28, 26] for a in A+B)
    choices = {}
    trie(past, wt, choices)
    details = {}
    for p, (_, opts) in choices.items():
        k = len(p)
        s = -(-1)**times(words[0][0])[k] % 3
        c, = {(paths[a][k][1]-paths[a][k][0]) % 3 for a in opts}
        details[p] = c, opts, {(0, (c+s) % 3), (s, c)}
    marks = seen(paths, details, 1, wt)
    raw = weighted = F(0)
    for ref, (x, y) in product(refs, pairs):
        opts = marks[ref][j]
        assert not opts[x][0] and opts[y][0] and set(A+B) <= set(opts)
        term = len(faces)*switch*wt[x]*wt[y]/(12*n*len(row)*sum(wt[a] for a in ids))
        raw += term
        weighted += term*(opts[x][1]*opts[y][1])**2
    return (len(words), len(graph), n, len(row), len(ids), len(faces), len(hits),
            sum(len(h) > 1 for h in hits.values()), len(refs), len(pairs),
            switch.numerator, switch.denominator, raw.numerator, raw.denominator,
            weighted.numerator, weighted.denominator)


if __name__ == '__main__':
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(HEADER)
    writer.writerow(measure())
