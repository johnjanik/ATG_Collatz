"""Check support, all pair spectra, and the quantitative displacement bounds."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product

from check_collision_energy import link
from check_increments import read
from check_matched_carries import explicit
from check_rank_trees import load_schedule
from check_separated import odd
from check_shared import entropy, logs
from matched_carries import LINES


def signatures(group, past):
    """List every possible four-leaf tree by its two split levels."""
    out = defaultdict(list)
    choices = defaultdict(set)
    for a, b in combinations(sorted(group), 2):
        p, q = past[a], past[b]
        j = next(i for i in range(12) if p[i] != q[i])
        if (p[j]-q[j]) % 2:
            choices[p[:j]].update((a, b))
    for quad in combinations(sorted(group), 4):
        x = [past[t] for t in quad]
        k = next(i for i in range(12) if len({w[i] for w in x}) > 1)
        if len({w[k] for w in x}) != 2 or sum(w[k] % 2 for w in x) != 2:
            continue
        nodes = [x[0][:k]]
        for b in range(2):
            y, z = [w for w in x if w[k] % 2 == b]
            j = next(i for i in range(k+1, 12) if y[i] != z[i])
            if (y[j]-z[j]) % 2:
                nodes.append(y[:j])
        if len(nodes) == 3 and len(nodes[1]) == len(nodes[2]):
            out[frozenset(nodes)].append(quad)
    return choices, out


def statistics(ids, past, certs, marks, weights):
    cubes, through, affine = set(), set(), set()
    one = {a for p in marks for a in ids if past[a][:len(p)] == p}
    schedules = set()
    for cert, values in certs.items():
        if cert <= marks:
            schedules.add(tuple(sorted(set(map(len, cert)))))
            for quad in values:
                cubes.add(quad)
                through.update(quad)
                if sum(quad[1:3]) == quad[0]+quad[-1]:
                    affine.update(quad)
    packed = sum(load_schedule(past, weights, marks, i) for i in schedules)
    totals = [sum(weights[a] for a in group)
              for group in (one, ids if through else (), through, affine)]
    return (*totals[:3], packed, totals[3]), cubes


def check_line(idx, example):
    words, graph, cells = explicit(example)
    pi = example[2].index(1)
    past = {u: tuple(odd(triple[pi])) for u, triple in words.items()}
    n = sum(map(len, graph.values()))
    rows = [r for r in read('tree_differences') if r[0] == idx]
    assert [(r[1], r[2]) for r in rows] == list(product((1, 2, 3, 4, 5, 6, 8, 12), range(4)))
    totals = defaultdict(lambda: [F(0)]*5)
    all_shifts = defaultdict(set)
    genuine = set()
    for i, edges in graph.items():
        groups = defaultdict(set)
        for a, fs in edges.items():
            for face in fs:
                groups[face, i < a].add(a)
        for ids, copies in Counter(map(frozenset, groups.values())).items():
            if len(ids) < 2:
                continue
            weights = {a: F(1, len(edges[a])) for a in ids}
            choices, certs = signatures(ids, past)
            if not choices:
                continue
            scale = F(copies, n*len(edges))
            minor, hit, carry = {}, {}, {}
            for p, options in choices.items():
                j = len(p)
                counts = Counter()
                for a in options:
                    counts[cells[i, a][j]] += weights[a]
                (s, d), (t, e) = counts
                assert (d-s) % 3 == (e-t) % 3
                minor[p] = min(counts.values())
                carry[p] = (d-s) % 3
                hit[p] = {u for u in edges if cells[i, u][j] in ((s, e), (t, d))}
            cache = {}
            for _, length, level, *_ in rows:
                key = length, level
                marks = defaultdict(set)
                for p in choices:
                    j, k = len(p), max(0, len(p)-length+1)
                    grp = [q for q in choices if len(q) == j and q[:k] == p[:k]]
                    wrong = sum(minor[q] for q in grp if carry[p] != carry[q])
                    if 10*wrong > level*sum(minor[q] for q in grp):
                        continue
                    for ref in hit[p]:
                        refs = {u for u in edges if cells[i, u][:k] == cells[i, ref][:k]}
                        if 10*len(refs-hit[p]) <= level*len(refs):
                            marks[ref].add(p)
                for m, freq in Counter(map(frozenset, marks.values())).items():
                    if m not in cache:
                        cache[m] = statistics(ids, past, certs, m, weights)
                    answer, cubes = cache[m]
                    for j, value in enumerate(answer):
                        totals[key][j] += scale*value*freq
                    for quad in cubes:
                        genuine.add(quad)
                        all_shifts[key].add(tuple(sorted(abs(u-i) for u in quad)))
    old = {row[:3]: row for row in read('rank_trees')}
    for row in rows:
        key = row[1:3]
        quads = all_shifts[key]
        top, energy = 0, 0
        for q, t in product(quads, repeat=2):
            m = Counter(a-b for a in q for b in t)
            hist = sorted(m.values(), reverse=True)
            assert dominates([4]+[2]*4+[1]*4, hist)
            top = max(top, sum(hist[:5]))
            energy = max(energy, sum(x*x for x in hist))
        assert row[3:] == (*(round(w*10**9) for w in totals[key]), len(quads), top, energy)
        assert (row[4], row[6]) == (old[row[:3]][8], old[row[:3]][10])
    if idx == 1:
        assert len(genuine) == 1
        assert {q[0] for q in all_shifts[1, 0]} == {14426613, 83365794, 84185352}
        for q in all_shifts[1, 0]:
            assert tuple(x-q[0] for x in q) == (0, 26121366, 50193837, 76315203)
        quad, = genuine
        for j in range(3):
            a, b, c, d = [words[u][j] for u in quad]
            assert (a ^ b) & (a ^ c) == 0 and a ^ b ^ c ^ d == 0
            assert link(a)+link(d) == link(b)+link(c)
        for step, j in [(26121366, 17), (50193837, 20)]:
            assert (step*3**13) % 3**j == 0 and (step*3**13) % 3**(j+1)
    else:
        assert not genuine
    print('Verified all weighted supports, terminal differences and trees for line', idx)


def dominates(bound, values):
    return sum(values) == sum(bound) and all(
        sum(bound[:j]) >= sum(values[:j]) for j in range(1, len(bound)+1))


def small_trees():
    # All full two-split trees in Z/27, with any one rank skipped.
    trees = set()
    for s, t in combinations(range(3), 2):
        for keys in combinations(range(27), 4):
            if all(all(len({w//3**j % 3 for w in keys if w % 3**j == u})
                           == 1+int(j in (s, t)) for u in {w % 3**j for w in keys})
                   for j in range(3)):
                trees.add(keys)
    for a, b in product(trees, repeat=2):
        v = sorted(Counter((x-y) % 27 for x in a for y in b).values(), reverse=True)
        assert dominates([4]+[2]*4+[1]*4, v)
        if a == b:
            real = Counter(x-y for x in a for y in b)
            assert (sum(t*t for t in real.values()) == 36) == (a[0]+a[-1] == a[1]+a[2])
    print('All', len(trees)**2, 'ordered pairs of two-split ternary trees passed.')


def constants():
    h = F('40.7795')
    assert F('1.5')*(h-F('12.50')) == F('42.41925')
    assert F('1.5')*(h-F('12.50'))-h == F('1.63975')
    assert F('1.5')*(h-F('1.34')-F('11.16')*F('1.05')) == F('41.58225')
    assert h-F('1.34')-F('11.16')*F('1.05') == F('27.7215')
    assert F('1.5')*(h-F('1.34')-F('11.16')*F('1.05'))-h > F('.802')
    assert 1-1/F('1.05') == F(1, 21)
    near = h-F('1.34')-F('11.16')*F('1.002')
    assert near == F('28.25718') and F('1.5')*near-h > F('1.606')
    assert 1-1/F('1.002') == F(1, 501)
    assert 31576*logs(3)[1] < 50048
    assert (F('28.2795')-31576*entropy(F(1, 31576), 0)-1)/50048 > F('.000217')
    assert 11*entropy(F(1, 22), 1) > F('.98')
    assert logs(3)[1] < 2
    print('Certified the two population thresholds and the selection fraction.')


if __name__ == '__main__':
    constants()
    small_trees()
    for i, example in enumerate(LINES, 1):
        check_line(i, example)
