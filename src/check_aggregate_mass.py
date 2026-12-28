"""Whole-word checks for the three-path probability, plus rational margins."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import lcm

from check_increments import read
from check_matched_carries import explicit
from check_quotient_faces import full_bins
from check_separated import odd
from check_shared import entropy, logs, DL, PU
from matched_carries import LINES
from partner_witness import CASE

LENGTH = (1, 2, 4, 8, 12)
PRICE = (20, 100, 0)


def ceiling(u, v):
    return (u+v-1)//v


def initial(ids, paths, times, idx, wt):
    # One first-side pool. Compute the least inverse t for each actual
    # path and target, using masses at the two different cuts.
    table = defaultdict(dict)
    for j in range(12):
        groups = defaultdict(list)
        for i in ids:
            groups[times[i][:j]].append(i)
        nodes = {}
        for prefix, row in groups.items():
            by_cell = Counter()
            for i in row:
                by_cell[paths[i][j]] += wt[i]
            if len(by_cell) == 2:
                (o, c), (s, v) = sorted(by_cell)
                assert o == 0 and (s+c) % 3 == v
                a, b = by_cell[o, c], by_cell[s, v]
                nodes[prefix] = idx.get((j, s, c), -1), ceiling(a+b, min(a, b)), F(a*b, a+b)
        if not nodes:
            continue
        for length in LENGTH:
            cut = max(0, j-length+1)
            folded = defaultdict(Counter)
            den = Counter()
            for prefix, row in groups.items():
                den[prefix[:cut]] += sum(wt[i] for i in row)
                if prefix in nodes:
                    h, _, score = nodes[prefix]
                    folded[prefix[:cut]][h] += score
            for prefix, (h, need, _) in nodes.items():
                # idx includes all targets that can split in this key.
                assert h >= 0
                cols = folded[prefix[:cut]]
                if len(cols) != 1:
                    continue
                cost = den[prefix[:cut]]/cols[h]
                for i in groups[prefix]:
                    table[length, i][h] = max(need, ceiling(cost.numerator, cost.denominator))
    return table


def build(paths, bins, idx, row):
    n = len(row)
    prefixes = [{i: {u for u in row if paths[u][:cut] == paths[i][:cut]}
                 for i in row} for cut in range(13)]
    no = {h: {i for i, x in paths.items() if x[j] not in ((s, c), (0, (s+c) % 3))}
          for (j, s, c), h in idx.items()}
    pure = defaultdict(set)
    for (j, s, c), h in idx.items():
        for i in set(row)-no[h]:
            for length in LENGTH:
                if prefixes[max(0, j+1-length)][i].isdisjoint(no[h]):
                    pure[length, i].add(h)

    for z, counts in bins.items():
        total = sum(counts.values())
        mass = {}
        for level in prefixes:
            for group in level.values():
                group = frozenset(group)
                if group not in mass:
                    mass[group] = sum(counts[i] for i in group)
        path = {i: [frozenset(level[i]) for level in prefixes] for i in counts}
        need = {i: max(ceiling(total*len(v), n*mass[v]) for v in path[i]) for i in counts}
        cold, hit, miss = set(), {}, defaultdict(dict)
        for (j, s, c), h in idx.items():
            missing = {i for i in counts if i in no[h]}
            if not missing:
                cold.add(h)
                continue
            frac = {v: sum(counts[i] for i in v & missing) for v in mass}
            hit[h] = ceiling(total, sum(counts[i] for i in missing))
            for i in missing:
                miss[i][h] = max(ceiling(mass[v], frac[v]) for v in path[i][:j+1])
        yield z, total, cold, hit, miss, need, pure


def check(example, graph_id, data):
    words, graph, cells = explicit(example)
    whole = full_bins(example)
    times = {i: tuple(odd(x[example[2].index(1)])) for i, x in words.items()}
    n = sum(map(len, graph.values()))
    answers = defaultdict(Counter)
    for base, row in graph.items():
        paths = {i: cells[base, i] for i in row}
        idx = {(j, s, c): h for h, (j, c, s) in
               enumerate(product(range(12), range(3), (1, 2)))}
        den = lcm(*(len(x) for x in row.values()))
        wt = {i: den//len(x) for i, x in row.items()}
        pools, bybin = defaultdict(list), defaultdict(Counter)
        for i, faces in row.items():
            for f in faces:
                z = whole[f]
                bybin[z][i] += wt[i]
                pools[f, base < i].append(i)
        merged = defaultdict(Counter)
        for (f, _), ids in pools.items():
            if len(ids) > 1:
                merged[tuple(ids)][whole[f]] += 1
        profiles = list(build(paths, bybin, idx, row))
        left = defaultdict(Counter)
        for ids, freq in merged.items():
            nodes = initial(ids, paths, times, idx, wt)
            for (length, i), stamps in nodes.items():
                for z, _, _, hit, _, _, pure in profiles:
                    if not freq[z]:
                        continue
                    for inv in PRICE:
                        mask = frozenset(h for h, need in stamps.items()
                                         if not inv or max(need, hit[h]) <= inv)
                        if mask:
                            left[length, inv][mask, z] += freq[z]*wt[i]
        for z, total, cold, hit, miss, need, pure in profiles:
            weights = bybin[z]
            for key, choices in left.items():
                length, inv = key
                # The actual two reference partners are ordered and different.
                # For each pure first reference, aggregate the second ones
                # by the exact subset of ranks where they certify type II.
                valid = [i for i in weights if not inv or need[i] <= inv]
                tests = Counter()
                useful = frozenset().union(*(v for v, z0 in choices))
                for i, other in permutations(valid, 2):
                    cand = useful & pure[length, i]
                    if cand:
                        mixed = frozenset(h for h in cand if h in miss[other] and
                                          (not inv or miss[other][h] <= inv))
                        tests[cand, mixed, cand & pure[length, other]] += weights[i]*weights[other]
                num = Counter()
                for (all_set, mixed, double), p in tests.items():
                    for (v, z0), q in choices.items():
                        overlap = v & all_set
                        if not overlap:
                            continue
                        for a, size in enumerate((len(overlap), len(overlap & cold), len(v & mixed))):
                            num[a] += p*q*(size >= 1)
                            num[a+3] += p*q*(size >= 2)
                            num[a+6] += p*q*size
                        num[9] += p*q*(z == z0)
                        double_size = len(overlap & double)
                        num[10] += p*q*(double_size >= 1)
                        num[11] += p*q*(double_size >= 2)
                        num[12] += p*q*double_size
                for k, v in num.items():
                    answers[key][k] += F(v, total*n*len(row)*den**2)
    for key in product(LENGTH, PRICE):
        vals = answers[key]
        got = tuple(round(vals[i]*10**12) for i in range(13))
        assert got == data[(graph_id,)+key], (graph_id, key, got, data[(graph_id,)+key])
        for i in range(13):
            if not got[i]:
                assert not vals[i]  # zeros in the paper are exact
    print(f'Checked all 15 rows of graph {graph_id} using explicit whole words.', flush=True)


def margins():
    b, deg, width = F('125.15'), 46863, F('40.77')
    assert (1-DL)*PU*10**6 < 31576
    assert 10**6*DL-8*((1-DL)*10**6+520)-441700 > 103739
    base = 103739+1276
    assert base-deg-15102-100 == 42950
    assert base-2*deg-9532-3*b-300+width > 1122
    for cap, threshold in ((36000, 1906), (2100, 69706)):
        assert base-2*cap-2*15102-b-300-520+width > threshold
    assert 441700 > 2*43588 and 441700 > 21100
    assert 10**6*entropy(F(1, 10**7), 0)+logs(6*9**3)[1]/10 < 4
    assert 103739+724+F('274.8')-b > 104612
    assert entropy(PU, 1)*10**6-F('84.3705')-b > 949746
    assert (1-F('.94995554'))*8*10**6-552 > 399803
    assert b*(1-b/31576) < F('124.654')
    assert 1/(22*b) > F('.000363')
    for alpha, limit, size in ((F('.1'), F('3.181'), F('37.58')),
                               (F('.001'), F('.039'), F('40.73'))):
        chi = 31576*entropy(alpha/31576, 0)+alpha*logs(6*9**3)[1]
        assert chi < limit and size+limit < width
    for margin, target, q, roles, slack in (
            (42588, 42500, 1, 1, '43.23'), (845, 800, 2, 2, '.23'),
            (1504, 800, 2, 2, '659.23'), (69304, 69000, 2, 2, '259.23'),
            (18371, 17000, 32, 1, '1171.23'), (2549, 1800, 32, 2, '554.23')):
        assert margin+(q-1)*width-4-width*q-5*(q-roles)-target == F(slack) > 0
    # Direct and converse probability calibrations in units of M.
    t, beta, w = F('0.00000001'), F('.001'), F('.1')
    upper = 31576*(entropy(2*t/(1-4*t), 0)+6*t)+b*t
    assert upper < F('.01896')
    assert (1-upper-b*t-beta)/(b-beta) > F('.00783')
    assert ((1-upper)**2/b-beta)/(b-beta) > F('.00005345')
    price = 1/(1-w)+1/(w-t)
    assert (1-upper-b*t/(w-t)-price*beta)/(price*(b-beta)) > F('.0006975')
    assert entropy(F('.05'), 1)*F('.001') > F('.00028639')
    for cost, left, both in (
            ('0.1', '0.00079904', '0.00000063846'),
            ('1', '0.00799041', '0.000063846'),
            ('10', '0.0799041', '0.00638466'),
            ('28.27', '0.225888', '0.0510258')):
        assert F(cost)/b >= F(left) and (F(cost)/b)**2 >= F(both)
    print('Verified the entropy-depth exponents and the rank-mask cost.', flush=True)


if __name__ == '__main__':
    margins()
    rows = list(read('aggregate_mass'))
    data = {x[:3]: x[3:] for x in rows}
    assert len(data) == len(rows) == 60
    for i, example in enumerate(LINES+(CASE,), 1):
        check(example, i, data)
