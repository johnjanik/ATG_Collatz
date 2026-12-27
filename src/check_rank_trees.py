"""Whole-link checks, explicit rank schedules and rational rate bounds."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, lcm

from check_increments import read
from check_matched_carries import explicit
from check_separated import odd
from check_shared import DL, entropy, logs
from matched_carries import LINES
from rank_trees import fold, trie


def load_schedule(paths, weights, marks, ranks):
    """Direct max mass for one specified schedule, ignoring skipped levels."""
    state = {paths[u]: weights[u] for u in weights}
    assert len(state) == len(weights)
    for j in reversed(ranks):
        counts = defaultdict(Counter)
        for p, w in state.items():
            if p[:j] in marks:
                counts[p[:j]][p[j] % 2] += w
        state = {p: 2*min(c[0], c[1]) for p, c in counts.items() if len(c) == 2}
    return sum(state.values())


def relabel(paths, weights, marks):
    """Assign each leaf its own subset, without forming a trie."""
    code = dict.fromkeys(weights, 0)
    for p in sorted(marks, key=len, reverse=True):
        j = len(p)
        groups = defaultdict(list)
        for u in weights:
            if paths[u][:j] == p:
                groups[code[u]].append(u)
        for group in groups.values():
            nums = Counter()
            for u in group:
                nums[paths[u][j] % 2] += weights[u]
            small = int(nums[0] >= nums[1])
            for u in group:
                if paths[u][j] % 2 == small:
                    code[u] += 1 << j
    hist = Counter()
    for u in weights:
        hist[code[u]] += weights[u]
    return hist


def pack(paths, weights, marks):
    """Build the packed submeasure at each leaf by proportional withdrawal."""
    mass = {u: {0: F(v)} for u, v in weights.items()}
    for p in sorted(marks, key=len, reverse=True):
        j = len(p)
        ids = [u for u in weights if paths[u][:j] == p]
        for s in set().union(*(mass[u] for u in ids)):
            side = Counter()
            for u in ids:
                side[paths[u][j] % 2] += mass[u].get(s, 0)
            common = min(side[0], side[1])
            if common:
                for u in ids:
                    if mass[u].get(s):
                        take = mass[u][s]*common/side[paths[u][j] % 2]
                        mass[u][s] -= take
                        mass[u][s | (1 << j)] = take
    # Test capacity at every atom and balance at every reached pivot prefix.
    hist, diff = Counter(), Counter()
    for u, lane in mass.items():
        assert min(lane.values()) >= 0 and sum(lane.values()) == weights[u]
        for s, v in lane.items():
            if not v:
                continue
            hist[s] += v
            for j, a in enumerate(paths[u]):
                if s >> j & 1:
                    assert paths[u][:j] in marks
                    diff[s, paths[u][:j]] += (-1)**a*v
    assert not any(diff.values())
    return hist


def full_check():
    # Three ranks, including two different children with the same parity.
    paths = dict(enumerate(product((4, 5, 6), (2, 3), (0, 1))))
    nodes = sorted({p[:j] for p in paths.values() for j in range(3)})
    for weights in (dict.fromkeys(paths, 1), {i: (13*i+5) % 19+1 for i in paths}):
        tree = trie(paths, weights, {})
        for m in range(1 << len(nodes)):
            marks = {p for j, p in enumerate(nodes) if m >> j & 1}
            code, cap, fair = fold(tree, marks)
            assert fair == pack(paths, weights, marks)
            assert code == relabel(paths, weights, marks)
            for a in range(8):
                ranks = [j for j in range(3) if a >> j & 1]
                value = load_schedule(paths, weights, marks, ranks)
                assert value == cap[a]
                assert (1 << len(ranks))*sum(w for i, w in code.items() if i & a == a) <= value
            for d in range(1, 4):
                for t in range(1, d+1):
                    lhs = (1 << t)*comb(d, t)*sum(w for i, w in code.items() if i.bit_count() >= d)
                    assert lhs <= sum(w for i, w in cap.items() if i.bit_count() == t)
    print('Checked every marking of a three-level tree for two weight profiles.')


def measure(pasts, weights, mins, marks):
    code = relabel(pasts, weights, marks)
    ranks = sorted(set(map(len, marks)))
    pairs = sum(load_schedule(pasts, weights, marks, s) for s in combinations(ranks, 2))
    assert not any(load_schedule(pasts, weights, marks, s) for s in combinations(ranks, 3))
    tail = sum(w for i, w in code.items() if i.bit_count() >= 2)
    hit = sum(mins[p] for p in marks)
    assert 2*hit == sum(load_schedule(pasts, weights, marks, (j,)) for j in ranks)
    mean = sum(w*i.bit_count() for i, w in code.items())
    assert mean <= hit and 4*tail <= pairs
    packed = pack(pasts, weights, marks)
    depth = sum(w*i.bit_count() for i, w in packed.items())
    two = sum(w for i, w in packed.items() if i.bit_count() >= 2)
    assert depth <= 2*hit
    # For these graphs the feasible packing reaches the sum of individual
    # upper bounds, hence it is optimal for the depth-two objective.
    assert two == pairs
    return hit, mean, tail, pairs, bool(pairs)*sum(weights.values()), depth, two, 2 if pairs else int(bool(hit))


def verify(index, example):
    words, graph, cells = explicit(example)
    pi = example[2].index(1)
    traces = {u: tuple(odd(row[pi])) for u, row in words.items()}
    tests = list(product((1, 2, 3, 4, 5, 6, 8, 12), range(4)))
    totals = {t: [F(0)]*8+[0] for t in tests}
    n = sum(map(len, graph.values()))
    for i, row in graph.items():
        groups = defaultdict(set)
        for u, opts in row.items():
            for face in opts:
                groups[face, u > i].add(u)
        for ids, mult in Counter(map(frozenset, groups.values())).items():
            if len(ids) < 2:
                continue
            den = lcm(*(len(row[u]) for u in ids))
            prob = {u: den//len(row[u]) for u in ids}
            unit = F(mult, den*n*len(row))
            mins, opp, carries = {}, {}, {}
            for j in range(12):
                for p in {traces[u][:j] for u in ids}:
                    h = Counter()
                    for u in ids:
                        if traces[u][:j] == p:
                            h[cells[i, u][j]] += prob[u]
                    if len(h) < 2:
                        continue
                    (a, x), (b, y) = h
                    assert (a-x) % 3 == (b-y) % 3
                    mins[p] = min(h.values())
                    carries[p] = (x-a) % 3
                    opp[p] = {u for u in row if cells[i, u][j] in ((a, y), (b, x))}
            cache = {}
            for length, level in tests:
                total = totals[length, level]
                marked = defaultdict(set)
                mass = 0
                for p, val in mins.items():
                    j = len(p)
                    k = max(0, j+1-length)
                    common = [q for q in mins if len(q) == j and q[:k] == p[:k]]
                    bad = sum(mins[q] for q in common if carries[q] != carries[p])
                    if 10*bad > level*sum(mins[q] for q in common):
                        continue
                    for ref in row:
                        pool = {u for u in row if cells[i, ref][:k] == cells[i, u][:k]}
                        if 10*len(pool-opp[p]) <= level*len(pool):
                            mass += val
                            if ref in opp[p]:
                                marked[ref].add(p)
                total[0] += mass*unit
                for marks, times in Counter(map(frozenset, marked.values())).items():
                    if marks not in cache:
                        cache[marks] = measure(traces, prob, mins, marks)
                    for j, value in enumerate(cache[marks][:-1], 1):
                        total[j] += unit*times*value
                    total[-1] = max(total[-1], cache[marks][-1])
    prior = {tuple(row[:3]): row[15] for row in read('matched_carries')}
    rows = [row for row in read('rank_trees') if row[0] == index]
    assert len(rows) == len(tests)
    for row, test in zip(rows, tests):
        a = totals[test]
        assert row == (index, *test, *(round(x*10**9) for x in a[:-1]), a[-1])
        assert row[3] == prior[row[:3]]
        assert (10-test[1])*a[0] <= 10*a[1] <= 10*a[0]
    print('Whole links and rational weights verified for line', index)


def rates():
    assert (1-DL)*10**6 < 31576*logs(3)[0]
    data = {(a, k): (F(b, 10**9), F(lam, 10**9))
            for a, k, _, _, _, b, _, lam, *_ in read('parity_residence')}

    def size(a, b, side=0):
        return a*entropy(b/a, side) if b and a != b else F(0)

    # Mask, radius, d, t, needed, color cost, rank count cost,
    # schedule exponent, likelihood loss, disjoint trees, references.
    for test in [
        '10 1 .64 .50 28.2795 17.145 10.902 .98 7.710 15.42 15.92',
        '10 1 .40 .30 24.600 17.145 7.085 .62 4.814 18.51 18.81',
        '10 0 1.81 1 28.2795 .076 28.116 2.79 13.594 26.10 27.10',
        '10 .25 1.47 1 28.2795 4.844 23.276 2.32 14.061 20.87 21.87',
        '520 .1 .32 .25 28.2795 22.273 5.771 .49 4.105 14.14 14.39',
        '600 .05 .06 .05 28.2795 27.030 1.227 .088 .947 12.75 12.80',
    ]:
        f, radius, d, t, need, c, budget, schedules, loss, trees, refs = map(F, test.split())
        source, u = {10: ((520, 10), '.076'), 520: ((520, 500), '20.235'),
                     600: ((0, 600), '25.961')}[f]
        b, lam = data[source]
        assert (f+F('84.3705')+lam*949400*b)/(1+lam*(898800//f)) < F(u)
        slots = 19 if f == 600 else 18
        assert slots*((1-DL)*10**6+520-f) < 949400
        assert F(u)+size(50565-f, radius) <= c
        assert size(F(31576), d) < budget and c+budget < need
        h = t+size(d, t, 1)
        assert h-F('.001') > schedules
        assert size(F(31576), t)-h < loss
        beta = F('40.7795')-c-F('.001')
        assert beta-loss-F('.001') > max(refs, trees+t)
        late = F('3.679') if need == F('24.600') else F(0)
        assert c+budget+late <= F('28.257')
        assert beta-budget-F('.001') > F('12.50')
        if d == F('.64'):
            assert beta-budget-F('.001') > F('12.73')
            assert beta-budget+d-F('.001') > F('13.37')
            assert size(d, t, 1) > F('.485')
        print('Certified', test)
    for cap, share in [('28.257', '.002'), ('28.047', '.0204')]:
        assert 1-F('11.16')/(F('39.4395')-F(cap)) > F(share)


if __name__ == '__main__':
    rates()
    full_check()
    for i, line in enumerate(LINES, 1):
        verify(i, line)
