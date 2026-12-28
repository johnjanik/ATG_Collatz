"""Recompute the two-draw face law using whole words and explicit split tests."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations

from check_collision_energy import link
from check_increments import read
from check_matched_carries import explicit
from check_separated import odd
from check_stride import CUTS, pieces
from matched_carries import LINES


def full_bins(example):
    aa, bb, middle, rr, ss = [list(pieces(*cut)) for cut in CUTS]
    inv = pow(2**56, -1, 3**33)
    pool = {link(w << 11)*3**13*inv % 3**33//3**13: w for w in middle}
    w = pool[example[0][0]]
    first = min(aa, key=link)
    labels = {}
    for l, pair in enumerate(combinations(bb, 2)):
        b = min(pair, key=link)
        for x, r in enumerate(rr):
            for y, s in enumerate(ss):
                word = first+(b << 4)+(w << 11)+(r << 31)+(s << 42)
                labels[l, x, y] = link(word)*inv % 3**33//3**31
    return labels


def admissible(ids, past, paths, length, weights):
    nodes = defaultdict(set)
    for a, b in combinations(ids, 2):
        j = next(t for t in range(12) if past[a][t] != past[b][t])
        if (past[a][j]-past[b][j]) % 2:
            nodes[past[a][:j]].update((a, b))
    carries, target = defaultdict(set), {}
    for prefix, options in nodes.items():
        j = len(prefix)
        k = max(0, j+1-length)
        (s, d), (t, e) = {paths[a][j] for a in options}
        assert (d-s) % 3 == (e-t) % 3
        carries[j, prefix[:k]].add((d-s) % 3)
        target[prefix] = {(s, e), (t, d)}
    for ref, path in paths.items():
        eligible = set()
        ranks = defaultdict(dict)
        for prefix in nodes:
            j = len(prefix)
            k = max(0, j+1-length)
            if len(carries[j, prefix[:k]]) == 1 and all(
                    other[j] in target[prefix] for other in paths.values() if other[:k] == path[:k]):
                eligible.update(nodes[prefix])
                for a in nodes[prefix]:
                    same = sum(weights[u] for u in nodes[prefix] if paths[u][j] == paths[a][j])
                    opposite = sum(weights[u] for u in nodes[prefix] if paths[u][j] != paths[a][j])
                    ranks[j][a] = min(1, opposite/same)
        yield ref, eligible, ranks


def two_faces(sets, groups, bins, price):
    """Joint probabilities by counting ordered face pairs at each terminal cell."""
    cells = defaultdict(Counter)
    for g in sets:
        for face in groups[g]:
            cells[face[1:]][g, bins[face]] += 1
    matrix = defaultdict(F)
    for items, times in Counter(tuple(sorted(c.items())) for c in cells.values()).items():
        support = [(g, z, cnt*price[g]) for (g, z), cnt in items]
        marginal = sum(w for g, z, w in support)
        for g, z, w in support:
            for h, y, v in support:
                matrix[g, h, z != y] += times*w*v/marginal
    assert sum(matrix.values()) == sum(len(groups[g])*price[g] for g in sets)
    return matrix


def verify(idx, example):
    words, graph, paths = explicit(example)
    pi = example[2].index(1)
    past = {a: tuple(odd(w[pi])) for a, w in words.items()}
    n = sum(map(len, graph.values()))
    bins = full_bins(example)
    totals = {l: [F(0)]*7 for l in (1, 2, 4)}
    maxima = Counter()
    score = {l: [F(0)]*3 for l in totals}
    for i, row in graph.items():
        traces = {a: paths[i, a] for a in row}
        weights = {a: F(1, len(f)) for a, f in row.items()}
        at = defaultdict(list)
        for a, faces in row.items():
            for face in faces:
                at[face, a < i].append(a)
        groups = defaultdict(list)
        for (f, _), ids in at.items():
            if len(ids) >= 2:
                groups[tuple(sorted(ids))].append(f)
        occ = defaultdict(list)
        price = {}
        available = defaultdict(list)
        marked = defaultdict(dict)
        for ids, faces in groups.items():
            s = sum(weights[a] for a in ids)
            price[ids] = 1/(n*len(row)*s)
            pairs = list(combinations(ids, 2))
            d = 2*len(faces)*sum(weights[a]*weights[b] for a, b in pairs)/(s*n)
            counts = Counter(b-a for a, b in pairs)
            for a, b in pairs:
                if counts[b-a] == 1:
                    available[a, b, len(ids)].append(ids)
            for length in totals:
                totals[length][0] += d
                for ref, eligible, ranks in admissible(ids, past, traces, length, weights):
                    for j, marks in ranks.items():
                        for a in marks:
                            if traces[a][j][0]:
                                continue
                            for b in marks:
                                if traces[b][j][0] and counts[abs(a-b)] == 1:
                                    marked[length, ref, j, a, b, len(ids)][ids] = marks[a]*marks[b]
                    for a, b in combinations(sorted(eligible), 2):
                        totals[length][1] += 2*len(faces)*price[ids]*weights[a]*weights[b]
                        if counts[b-a] == 1:
                            occ[length, ref, a, b].append(ids)
        matrices = {}
        for (length, ref, j, a, b, size), marks in marked.items():
            sets = tuple(available[min(a, b), max(a, b), size])
            if sets not in matrices:
                matrices[sets] = two_faces(sets, groups, bins, price)
            coeff = weights[a]*weights[b]/12
            score[length][0] += coeff*sum(len(groups[g])*price[g]*v for g, v in marks.items())
            for (g, h, diff), mass in matrices[sets].items():
                if g in marks and h in marks:
                    term = coeff*mass*marks[g]*marks[h]
                    score[length][1] += term
                    if diff:
                        score[length][2] += term
        combined = defaultdict(F)
        for (length, ref, a, b), sets in occ.items():
            combined[length, tuple(sets)] += 2*weights[a]*weights[b]
        for (length, sets), mass in combined.items():
            by_head, by_tail, support = defaultdict(set), defaultdict(set), set()
            for ids in sets:
                for f in groups[ids]:
                    by_head[f[0]].add(bins[f])
                    by_tail[f[1:]].add(bins[f])
                    support.add(bins[f])
            maxima[length] = max(maxima[length], len(support))
            for ids in sets:
                faces = groups[ids]
                head = {f for f in faces if by_head[f[0]]-{bins[f]}}
                tail = {f for f in faces if by_tail[f[1:]]-{bins[f]}}
                vals = (len(faces), len(faces)*int(len(support) > 1), len(tail),
                        len(head), len(tail & head))
                for j, count in enumerate(vals, 2):
                    totals[length][j] += count*price[ids]*mass
    for length, values in totals.items():
        yield (idx, length, *(round(value*10**9) for value in values), maxima[length],
               *(round(x*10**12) for x in score[length]))


if __name__ == '__main__':
    result = [r for i, case in enumerate(LINES, 1) for r in verify(i, case)]
    for x, y in zip(result, read('quotient_faces'), strict=True):
        assert x == tuple(y), (x, y)
    print('Verified nine two-draw rows by whole links and explicit faces.')
