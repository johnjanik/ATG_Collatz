"""Rebuild the full-word fourth graph and verify the conditional moments via ordered pairs."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product

from check_collision_energy import link
from check_increments import read
from check_matched_carries import explicit
from check_quotient_faces import full_bins
from check_quotient_deficit import verify_deficits
from check_separated import odd
from check_stride import CUTS, pieces
from partner_witness import CASE


def evaluate(length, j, weights, paths, past, refs):
    # Sum actual ordered draws at their common pivot past. No per-carry gate thresholds.
    nodes, total = defaultdict(list), Counter()
    for t in weights:
        prefix = past[t][:j]
        nodes[prefix].append(t)
        total[prefix] += weights[t]
    start = max(j+1-length, 0)
    trials, minority = defaultdict(Counter), defaultdict(Counter)
    for p, ids in nodes.items():
        left = [u for u in ids if paths[u][j][0] == 0]
        right = [u for u in ids if paths[u][j][0] != 0]
        if not left or not right:
            continue
        cell = None
        for u, v in product(left, right):
            s, d = paths[v][j]
            c = paths[u][j][1]
            assert (s+c) % 3 == d
            cell = s, c
            trials[p[:start]][cell] += weights[u]*weights[v]/total[p]
        assert len({paths[t][j] for t in ids}) == 2
        minority[p[:start]][cell] += min(sum(weights[t] for t in side) for side in (left, right))
    sums = [F(0)]*8
    for past0, choices in trials.items():
        den = sum(choices.values())
        for (s, c), w in choices.items():
            sums[0] += w
            for size, ok, mult in refs[length, j, s, c]:
                # First split sets the carry. Each repetition requires one new
                # split with that carry and an independently matching reference.
                step = w*ok/(den*size)
                v = F(size*mult, len(paths))*w
                for k in range(1, 6):
                    sums[k] += v*step
                    step *= step
                if ok == size and w == den:
                    sums[6] += v
                    sums[7] += F(size*mult, len(paths))*minority[past0][s, c]
    return sums


def verify():
    words, graph, traces = explicit(CASE)
    row = graph[0]
    paths = {u: traces[0, u] for u in row}
    past = {u: tuple(odd(words[u][0])) for u in row}
    bins = full_bins(CASE)
    # The generator orders heads by local link. Reorder the whole-word enumeration.
    b = list(pieces(*CUTS[1]))
    heads = list(combinations(b, 2))
    order = [list(map(set, heads)).index(set(pair))
             for pair in combinations(sorted(b, key=link), 2)]
    index = {}
    for x, y in product(range(30), repeat=2):
        by_z = Counter()
        for t in order:
            f = t, x, y
            index[f] = by_z[bins[f]]
            by_z[bins[f]] += 1
    refs = {}
    for length, j in product((1, 2, 4), range(12)):
        group = defaultdict(list)
        for p in paths.values():
            group[p[:max(0, j+1-length)]].append(p[j])
        for s, c in product((1, 2), range(3)):
            accepted = ((0, (c+s) % 3), (s, c))
            counts = Counter((len(v), sum(t in accepted for t in v)) for v in group.values())
            refs[length, j, s, c] = [(n, ok, m) for (n, ok), m in counts.items() if ok]
    values = {}
    for mask in range(4):
        hits = defaultdict(Counter)
        for u, faces in row.items():
            for f in faces:
                z = bins[f]
                code = (z % 3 if mask & 1 else -1, z // 3 if mask & 2 else -1)
                hits[u < 0, f[1:], index[f], code][u] += 1
        patterns = Counter(tuple(sorted(c.items())) for c in hits.values())
        for length in (1, 2, 4):
            lo, hi = [0]*8, [0]*8
            unit = 10**23
            for pattern, mult in patterns.items():
                weights = {u: F(cnt, len(row[u])) for u, cnt in pattern}
                for j in range(12):
                    for i, mass in enumerate(evaluate(length, j, weights, paths, past, refs)):
                        term = mass*mult*10**12*unit/(12*len(row))
                        lo[i] += term.numerator//term.denominator
                        hi[i] += -(-term.numerator//term.denominator)
            a = tuple(round(F(x, unit)) for x in lo)
            assert a == tuple(round(F(x, unit)) for x in hi)
            assert a[6] <= a[7]+1 <= 2*a[6]+2
            values[length, mask] = a
    assert [(*k, *v) for k, v in sorted(values.items())] == list(read('quotient_compatibility'))
    assert values[4, 3][0] < values[4, 0][0] and values[4, 3][3] > values[4, 0][3]
    print('Verified all four disclosures, ordered pairs and reference moments from whole links.')
    verify_deficits(row, paths, past, bins, index)


if __name__ == '__main__':
    verify()
