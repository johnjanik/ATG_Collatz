"""Whole-link check of terminal nesting and weighted switches, with no face masks."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations

from check_increments import read
from check_stride import CUTS, pieces
from check_matched_carries import explicit
from check_quotient_faces import admissible, full_bins
from check_separated import odd
from matched_carries import LINES


def switches(ids, j, x, y, words, past, traces, freq):
    out = defaultdict(set)
    for u, v in permutations(set(ids)-{x, y}, 2):
        if past[u][:j] != past[x][:j] or past[v][:j] != past[y][:j]:
            continue
        if any(freq[s-t] != 1 for s, t in ((x, v), (u, y), (u, v))):
            continue
        four = (x, y, u, v)
        if len(set().union(*(set(words[t]) for t in four))) != 12:
            continue
        if len({a-b for a, b in permutations(four, 2)}) < 12:
            continue
        out[bool(traces[u][j][0]), bool(traces[v][j][0])].add(frozenset((u, v)))
    flip = out.get((True, False), set())
    distinct = lambda sets: any(a.isdisjoint(b) for a, b in combinations(sets, 2))
    return bool(flip), distinct(flip), len(out) == 4, len(out) == 4 and all(map(distinct, out.values()))


def witness(graph, words, past, paths, labels):
    """Verify the two actual bin labels and all switched pairs on the first line."""
    i, ref, x, y, j = 24072471, 64620450, 18871236, -109487160, 3
    _, b, _, r, s = [list(pieces(*cut)) if k != 2 else [] for k, cut in enumerate(CUTS)]
    second = list(combinations(range(len(b)), 2))
    original = graph[i]
    traces = {a: paths[i, a] for a in original}
    weights = {a: F(1, len(faces)) for a, faces in original.items()}
    for z, pair in ((3, (31, 79)), (4, (79, 59))):
        face = (second.index(tuple(sorted(b.index(w) for w in pair))), r.index(319), s.index(303))
        assert labels[face] == z
        ids = sorted(u for u in original if u < i and face in original[u])
        assert len(ids) == 11
        marks = next(m for a, _, m in admissible(ids, past, traces, 1, weights) if a == ref)
        assert x in marks[j] and y in marks[j] and not traces[x][j][0] and traces[y][j][0]
        freq = Counter(a-b for a, b in permutations(ids, 2))
        assert freq[x-y] == 1
        found = set()
        for u, v in permutations(set(ids)-{x, y}, 2):
            if past[u][:j] != past[x][:j] or past[v][:j] != past[y][:j]:
                continue
            if traces[v][j][0] or not traces[u][j][0]:
                continue
            if any(freq[a-b] != 1 for a, b in ((x, v), (u, y), (u, v))):
                continue
            a = (x, y, u, v)
            if (len({c-d for c, d in permutations(a, 2)}) == 12
                    and len(set().union(*(set(words[t]) for t in a))) == 12):
                found.add((u, v))
        assert found == {(-116737290, -22433355), (-116737290, -26121366),
                         (-129797973, 3688011), (-129797973, 0)}
    print('Verified the common eleven-layer pool and four replacements in bins 3 and 4.')


def check(idx, example):
    words, graph, paths = explicit(example)
    pi = example[2].index(1)
    past = {a: tuple(odd(w[pi])) for a, w in words.items()}
    n = sum(map(len, graph.values()))
    labels = full_bins(example)
    if idx == 1:
        witness(graph, words, past, paths, labels)
    tests = 0
    totals = {length: [F(0)]*5 for length in (1, 2, 4)}
    for i, row in graph.items():
        traces = {a: paths[i, a] for a in row}
        weights = {a: F(1, len(faces)) for a, faces in row.items()}
        for side in (-1, 1):
            ordered = sorted((a for a in row if (a-i)*side > 0), key=lambda a: abs(a-i))
            for a, b in zip(ordered, ordered[1:]):
                assert row[b] <= row[a]
                tests += 1
            # Consequently every pool of size k consists of the first k entries.
            for k in range(2, len(ordered)+1):
                ids = ordered[:k]
                faces = row[ids[-1]]-(row[ordered[k]] if k < len(ordered) else set())
                by_tail = defaultdict(Counter)
                for face in faces:
                    by_tail[face[1:]][labels[face]] += 1
                # At fixed pool the original joint mass of each first face is the same.
                # Resample uniformly from the same tail and count the other bins.
                coeff = F(0)
                for hist in by_tail.values():
                    m = sum(hist.values())
                    coeff += F(m*m-sum(t*t for t in hist.values()), m)
                if not coeff:
                    continue
                coeff /= 12*n*len(row)*sum(weights[a] for a in ids)
                freq = Counter(a-b for a, b in permutations(ids, 2))
                flags = {}
                for length, sums in totals.items():
                    for _, _, choices in admissible(ids, past, traces, length, weights):
                        for j, scores in choices.items():
                            for x, y in permutations(scores, 2):
                                if traces[x][j][0] or not traces[y][j][0] or freq[x-y] != 1:
                                    continue
                                if (j, x, y) not in flags:
                                    flags[j, x, y] = switches(ids, j, x, y, words, past, traces, freq)
                                value = coeff*weights[x]*weights[y]*(scores[x]*scores[y])**2
                                sums[0] += value
                                for col, hit in enumerate(flags[j, x, y], 1):
                                    if hit:
                                        sums[col] += value
    assert tests == (477, 6, 428)[idx-1]
    print('Line', idx, 'verified', tests, 'consecutive inclusions.')
    for length, sums in totals.items():
        # The no-four-choice finding is an exact zero, not just a rounded column.
        assert sums[3] == sums[4] == 0
        cross, flip, disjoint, four, distinct = (round(s*10**12) for s in sums)
        yield (idx, length, cross, 0, flip, flip, 0, disjoint, four, four, 0, distinct)


def constants():
    """Rebuild the one-bit three-row rate and bound both simultaneous-bin charges."""
    from check_shared import PL, entropy, logs

    j, j0 = F('50044.48'), F('50044.46')
    d = entropy(PL, 0)
    assert entropy(F('.011'), 0) < F('.09')
    h = 10**6-j
    cap = F('125.15')
    u = F('.18')
    rate = logs(((1+3*u*u)**7+3*(1-u*u)**7)/4)[1]
    plus, minus = logs(1+u), logs(1-u)
    gain = PL*plus[0]+(1-PL)*minus[0]
    for e in (0, 520):
        cost = (6*(d*j+F('1.439')*e)+(9+rate)*(j+e)+12*(2+e)
                +42*plus[1]-21*(j0*gain+e*minus[0])+26*(520-e))
        margin = h+724+6*F('40.77')-6-cost
        assert margin > 238773
        assert margin-j*d-2*j-6*cap > 90393
    s = h-8*(j+520)-441700
    cuts = 2*(9*d-8)*j+(9*F('1.439')-8-F('.4'))*520-43380
    assert s > 103739 and cuts < 13996
    for q, loss in ((3, 29300), (4, 22000), (6, 14600)):
        budget = s+724-cuts-1106-100-(q+2)*cap-q*(loss+1)
        assert budget > 507
    print('Verified the terminal and fixed-key margins for all indicated losses.')


if __name__ == '__main__':
    constants()
    rows = [row for idx, example in enumerate(LINES, 1) for row in check(idx, example)]
    assert rows == list(read('varying_partners'))
    for row, base in zip(rows, read('quotient_faces'), strict=True):
        assert row[:2] == base[:2] and row[2] == base[-1]
    print('Verified all switch columns and the three original cross-bin weights per line.')
