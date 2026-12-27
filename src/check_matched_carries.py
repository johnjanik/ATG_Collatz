"""Rebuild terminal lines with whole links, then sum at each pivot prefix directly."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product

from check_collision_energy import link, minimum
from check_increments import read
from check_separated import odd
from check_shared import entropy
from check_stride import CUTS, pieces
from check_triple_carries import peel, rectangles
from matched_carries import LINES


def admissible(values, v):
    if len(set(values)) < 12:
        return False
    sums = {}
    for mask in range(1 << 12):
        bits = tuple((mask >> i) & 1 for i in range(12))
        key = sum(bits), sum(x*y for x, y in zip(values, bits))
        vec = bits[:6], tuple(a+b for a, b in zip(bits[6:9], bits[9:])), sum(
            a*b for a, b in zip(bits[9:], v))
        if sums.setdefault(key, vec) != vec:
            return False
    return True


def explicit(example):
    six, p, v, designated = example
    pi = v.index(1)
    d, g = 3**33, 3**31
    inv = pow(2**56, -1, d)
    aa, bb, middle, rr, ss = [list(pieces(*cut)) for cut in CUTS]
    pool = {link(w << 11)*3**13*inv % d//3**13: w for w in middle}
    rows = {}
    for x in pool:
        for delta in (-3**20, 0, 3**20):
            t = x+delta-p[pi]
            z = tuple(a+t*b for a, b in zip(p, v))
            if (all(a % 3**20 in pool for a in z) and list(z) == sorted(z)
                    and max(z+six)-min(z+six) < 3**18):
                rows[t] = z
    words = {i: tuple(pool[z % 3**20] for z in row) for i, row in rows.items()}
    tables = {i: defaultdict(set) for i in rows}
    outer = {}
    for (a, b), (x, y) in product(product(range(2), range(7)), product(range(30), repeat=2)):
        o = aa[a]+(bb[b] << 4)+(rr[x] << 31)+(ss[y] << 42)
        outer[a, b, x, y] = o
        z = {link(o+(pool[u] << 11))*inv % d//g for u in six}
        if len(z) > 1:
            continue
        label, = z
        for i, triple in words.items():
            if all(link(o+(w << 11))*inv % d//g == label for w in triple):
                tables[i][a, b].add((x, y))
    faces = {i: rectangles({k: peel(table[k]) for k in product(range(2), range(7))})
             for i, table in tables.items()}
    assert set.intersection(*(faces[t] for t in designated))
    graph, traces = defaultdict(dict), {}
    for i, u in combinations(sorted(rows), 2):
        full = faces[i] & faces[u]
        if not full or not admissible(six+rows[i]+rows[u], v):
            continue
        label, x, y = min(full)
        for a, b in product(range(2), list(combinations(range(7), 2))[label]):
            o = outer[a, b, x, y]
            get = lambda z: link(o+(z << 11))*inv % d
            pts = [get(pool[t]) for t in six]+[get(w) for t in (i, u) for w in words[t]]
            assert len({z//g for z in pts}) == 1
            assert [q-p0 for q, p0 in zip(pts[9:], pts[6:9])] == [
                (u-i)*w*3**13 for w in v]
        for t, s in ((i, u), (u, i)):
            graph[t][s] = full
            prev = odd(o+(words[t][pi] << 11))
            cur = odd(o+(words[s][pi] << 11))
            sign = 1 if t < s else -1
            ag = 2**56*abs(s-t)*3**13
            path = []
            for l in range(13, 25):
                h = sign*((-1)**cur[l]-(-1)**prev[l]) % 3
                path.append((h, ag//3**l % 3))
            traces[t, s] = tuple(path)
    return words, graph, traces


@cache
def rate(t):
    if not t:
        return F(0)
    # Certified midpoint. The total absolute log error, even after
    # subtraction, is below 1e-10 per comparison over the twelve ranks.
    lo, hi = entropy(t, 0), entropy(t, 1)
    assert hi-lo < F(1, 10**13)
    return (lo+hi)/2


def evaluate(index, example, table):
    words, graph, paths = explicit(example)
    v = example[2]
    pi = v.index(1)
    n = sum(map(len, graph.values()))
    head = (len(words), len(graph), n, sum(len(a)**2 for a in graph.values()),
            sum(len(f) for a in graph.values() for f in a.values()))
    tests = sorted({(row[1], row[2]) for row in table})
    assert len(tests) == len(table) == 32
    ans = defaultdict(Counter)
    for i, row in graph.items():
        paths_i = {u: paths[i, u] for u in row}
        faces = defaultdict(list)
        prob = {u: F(1, len(a)) for u, a in row.items()}
        for u, opts in row.items():
            for f in opts:
                faces[f, i < u].append(u)
        for group, mult in Counter(map(tuple, faces.values())).items():
            factor = F(mult, n*len(row))
            if len(group) < 2:
                continue
            for j in range(12):
                def past(u, cut, joint):
                    slots = range(3) if joint else [pi]
                    return tuple(tuple(odd(words[u][t])[:cut+int(v[t] == 3)]) for t in slots)

                nodes = []
                for joint in (False, True):
                    parts = defaultdict(list)
                    for u in group:
                        parts[past(u, j, joint)].append(u)
                    level = []
                    for labels in parts.values():
                        cells = Counter()
                        for u in labels:
                            cells[paths_i[u][j]] += prob[u]
                        if len(cells) == 2:
                            a, b = cells.values()
                            level.append((labels, set(cells), min(a, b), (a+b)*rate(min(a, b)/(a+b))))
                    nodes.append(level)
                if not nodes[0]:
                    continue

                def hit(choices, r):
                    return all(x == paths_i[r][j][0] or d == paths_i[r][j][1]
                               for x, d in choices)

                for labels, cells, low, bits in nodes[0]:
                    first = labels[0]
                    totals = Counter()
                    parts = defaultdict(Counter)
                    for u in labels:
                        key = paths_i[u][j]
                        totals[key] += prob[u]
                        parts[past(u, j, True)][key] += prob[u]
                    x, y = totals
                    tv = 1-sum(min(a[x]/totals[x], a[y]/totals[y]) for a in parts.values())
                    finer = [node for node in nodes[1] if node[0][0] in labels]
                    left = sum(node[3] for node in finer)
                    survivors = {t: set(row) for t in range(4)}
                    for length in range(1, 13):
                        cut = max(0, j+1-length)
                        sets = defaultdict(list)
                        for r in row:
                            sets[paths_i[r][:cut]].append(r)
                        counts = Counter(sum(paths_i[r][j]) % 3 for r in sets[paths_i[first][:cut]])
                        peak = F(max(counts.values()), sum(counts.values()))
                        # Each comparison of a pair of possible first outcomes
                        # with a reference is performed directly on the cells.
                        @cache
                        def ratio(u, joint, ref):
                            num, den, same = F(0), F(0), F(0)
                            for ids, choices, cost, _ in nodes[joint]:
                                if past(u, cut, joint) == past(ids[0], cut, joint):
                                    num += cost*sum(hit(choices, r) for r in ref)
                                    den += cost*len(ref)
                                    if cells == choices:
                                        same += cost*len(ref)
                            return num/den, same/den

                        for lst in sets.values():
                            ref = tuple(lst)
                            ok = [r for r in ref if hit(cells, r)]
                            passed, common = ratio(first, False, ref)
                            for t in range(4):
                                target = F(10-t, 10)
                                if passed < target or peak >= target:
                                    survivors[t].difference_update(lst)
                                if (length, t) not in tests:
                                    continue
                                result = ans[length, t]
                                if common >= target and len(ok) >= len(lst)*target:
                                    result[7] += factor*len(lst)*low
                                if passed < target:
                                    continue
                                result[8] += factor*len(lst)*low
                                if not ok or peak >= target:
                                    continue
                                keep = sum(val for ids, _, _, val in finer
                                           if ratio(ids[0], True, ref)[0] >= target)
                                for k, value in enumerate((bits, bits-left, keep, left-keep,
                                                           bits*(0 < tv < 1), tv*bits, low)):
                                    result[k] += factor*len(ok)*value
                                result[9] += factor*len(set(ok) & survivors[t])*bits
    for row in table:
        _, length, t, *numbers = row
        assert tuple(numbers[:5]) == head
        result = ans[length, t]
        for k, target in enumerate(numbers[5:]):
            assert abs(result[k]*10**9-target) < F('0.499'), (index, length, t, k, target,
                                                               float(result[k]*10**9))
    print('Verified line', index, head, 'by explicit terminal tables and weighted cells.')


if __name__ == '__main__':
    data = list(read('matched_carries'))
    for index, e in enumerate(LINES, 1):
        evaluate(index, e, [row for row in data if row[0] == index])
