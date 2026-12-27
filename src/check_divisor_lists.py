"""Rational list bounds and whole-word verification of the divisor experiment."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd

from check_collision_energy import link, minimum
from check_increments import read
from check_shared import DL, DU, PL, PU, entropy, logs
from check_recurrence import CUTOFF
from check_stride import CUTS, pieces


def verify_rates():
    assert PL*logs(3)[1] < 1 < PU*logs(3)[0]
    assert DL < entropy(PU, 1)
    m, length = 10**6, 949940
    assert m*DL > length
    b = F("125.15")
    a = 724 - 5*b - F("14.9705") - F("42.5")
    assert (a, b-a) == (F("40.7795"), F("84.3705"))
    rows = list(read("divisor_rates"))
    assert len(set(r[:2] for r in rows)) == len(rows) == 31
    for height, f, windows, beta, x1, delta, x2 in rows:
        assert height in (520, 0)
        assert length > windows*(f+height+2)
        for rate, x, gain in ((beta, x1, 0), (delta, x2, F(delta, 1000))):
            t, x = a-F(rate, 1000), F(x, 10**12)
            assert 0 < t < a and 0 < x < F(1, 2)
            assert length*entropy(x, 0) < windows*t
            v = 2*length*x*(1-x)/m
            assert 0 < v < 2*(1-PU)
            bias = (PL-v/2)/(1-v)
            assert F(1, 2) < bias < 1
            deficit = m*(DL-v-(1-v)*entropy(bias, 0))+t-f-2
            assert deficit > b-a+gain+F(".009")
    assert (520, 410, 1019, 825, 772) in {(e, f, a, b, d) for e, f, a, b, _, d, _ in rows}
    print("Verified all 62 entropy and distance certificates by rational inequalities.")


def verify_comparison():
    b = F("125.15")
    lo, hi = (1-DU)*10**6, (1-DL)*10**6
    assert entropy(PL, 0) < DU
    allocation = 40000-b
    assert allocation+8000 < lo and 4*b < 4000 and 7000+2*b < lo
    assert 11+2*b < lo and 7*b < 1276
    assert hi+2*(b+allocation) < 8*lo-1276-b
    selections = 0
    for i, row in enumerate(CUTOFF):
        for j, threshold in enumerate(row):
            if i+j:
                assert (i+j)*lo-1276+6*b-40000-threshold-F(".001") > 4748
                selections += comb(5, i)*comb(3, j)
    assert selections == 255
    for cycles in (1, 2, 3):
        cost = max(0, b-552+(cycles-1)*(hi-2))
        assert cycles*lo-1276+6*b-40000-9000-cost > 519
    assert 6*b-724 == F("26.90") and 5*b-724 == F("-98.25")
    assert all(max(row[3], row[5]) < 98250 for row in read("divisor_rates"))
    print("Verified the sparse comparison margins for 255 coordinate and six matching tests.")


D, G, INV = 3**33, 3**31, pow(2**56, -1, 3**33)
BASE = (295567, 412367, 572320, 1575191, 1578758, 2597855)


def literal_tables():
    a, b, words, r, c = [list(pieces(*t)) for t in CUTS]
    labels = {w: ((link(w << 11)*3**13)*INV) % D for w in words}
    phases = {v//3**13: k for k, v in labels.items()}
    assert len(phases) == 11433
    shared = [phases[k] for k in BASE]
    anchor = labels[shared[0]]
    outer = [(x+(y << 4), z+(t << 11)) for x, y, z, t in product(a, b, r, c)]
    common = [(link(p)*3**25+(link(t) << 31))*INV % D for p, t in outer]
    early = list(product(a, b))
    # Check all 367 candidates via the unique centered representatives.
    triples = {}
    for w in words:
        if w >> 13 != 14:
            continue
        u = w % 8192
        triple = [u+(k << 13) for k in (14, 38, 7)]
        vals = [(labels[x]-anchor+D//2) % D-D//2 for x in shared+triple]
        if max(vals)-min(vals) < G:
            triples[u] = triple
    assert len(triples) == 81
    # Form each terminal table by nine whole-link quotients. For selected
    # cells also compute links directly from the 52 individual parity bits.
    shared_bins = [set((v+labels[x]) % D//G for x in shared) for v in common]
    tables, points = {}, {}
    for u, triple in triples.items():
        active = {}
        for i, pair in enumerate(early):
            cells = set()
            for j in range(i*900, (i+1)*900):
                row = [(common[j]+labels[x]) % D for x in triple]
                if j % 523 == 0:
                    left, tail = outer[j]
                    for w in shared+triple:
                        x = left+(w << 11)+(tail << 31)
                        assert minimum(x, 52) == 0
                        assert link(x)*INV % D == (common[j]+labels[w]) % D
                if len(shared_bins[j] | {v//G for v in row}) == 1:
                    cells.add(divmod(j % 900, 30))
                    assert row == sorted(row)
            while True:
                nr, nc = Counter(x for x, y in cells), Counter(y for x, y in cells)
                old = len(cells)
                cells = {(x, y) for x, y in cells if nr[x] >= 6 and nc[y] >= 6}
                if len(cells) == old:
                    break
            active[pair] = cells
        tables[u] = {(i, x, y) for i, pair in enumerate(combinations(b, 2))
                     for x, y in set.intersection(*(active[k] for k in product(a, pair)))}
        points[u] = tuple((labels[x]-anchor+D//2) % D-D//2 for x in triple)
    assert sum(bool(v) for v in tables.values()) == 39
    return tables, points


def forbidden():
    # Directly list the signed zero-sum relations, grouping by the
    # coefficients of the two first coordinates of the private triples.
    blocked = defaultdict(set)
    shared = [(x-BASE[0])*3**13 for x in BASE]
    for u in product((-1, 0, 1), repeat=6):
        off = sum(a*b for a, b in zip(u, shared))
        for v in product((-1, 0, 1), repeat=6):
            a, b = sum(v[:3]), sum(v[3:])
            if sum(u)+a+b:
                continue
            y, z = v[1]+v[4], v[2]+v[5]
            if any(u) or a or b or y or z:
                blocked[a, b].add(-off-(y*67222851+z*92064593)*3**13)
    return blocked


def alternatives(points, width):
    # Generate smooth steps from the gcd of two covered points. Enumerate
    # all nonempty residue classes by consecutive windows in sorted order.
    steps = {1}
    for x, y in combinations(sorted(set(points)), 2):
        d = y-x
        a = 1
        while d % a == 0:
            s = a
            while d % s == 0:
                if d < s*width:
                    steps.add(s)
                s *= 3
            a *= 2
    options = set()
    for s in steps:
        classes = defaultdict(list)
        for i, g in enumerate(points):
            classes[g % s].append((g//s, i))
        for group in classes.values():
            for start, _ in group:
                options.add(frozenset(i for x, i in group if start <= x < start+width))
    return [z for z in options if not any(z < v for v in options)]


def verify_experiment():
    tables, points = literal_tables()
    blocked = forbidden()
    edges = defaultdict(list)
    for u, v in combinations(sorted(points), 2):
        cells = tables[u] & tables[v]
        if not cells:
            continue
        p, q = points[u], points[v]
        if any((a*p[0]+b*q[0]) in bad for (a, b), bad in blocked.items()):
            continue
        diff = [x-y for x, y in zip(p, q)]
        assert len(set(diff)) == 1 and diff[0] % 3**16 == 0
        g = gcd(*diff)//3**16
        edges[u].append((g, cells))
        edges[v].append((g, cells))
    assert len(edges) == 38 and sum(map(len, edges.values())) == 1014
    data = iter(read("divisor_lists"))
    count = 0
    for u, mates in sorted(edges.items()):
        gs, weights = [g for g, cells in mates], [len(cells) for g, cells in mates]
        incidence = defaultdict(list)
        for i, (g, cells) in enumerate(mates):
            for cell in cells:
                incidence[cell].append(i)
        hist = Counter(tuple(v) for v in incidence.values())
        total = sum(weights)
        for k in range(0, 25, 2):
            width = 2**k
            options = alternatives(gs, width)
            unions = {x | y for x in options for y in options}
            close = set().union(*(set(product(x, x)) for x in options))
            opt = tuple(max(sum(w[i] for i in choice) for choice in family)
                        for w in ([1]*len(gs), weights) for family in (options, unions))
            buckets = [g//width for g in gs]
            pooled = F(sum(weights[i]*weights[j] for i, j in product(range(len(gs)), repeat=2)
                           if buckets[i] == buckets[j]), total)
            separate = sum(F(n*sum(buckets[i] == buckets[j] for i, j in product(ix, repeat=2)),
                             len(ix)) for ix, n in hist.items())
            assert pooled <= separate
            want = (u, k, len(tables[u]), len(gs), len(set(gs)), total, len(incidence),
                    len(close), sum(weights[i]*weights[j] for i, j in close), *opt,
                    pooled.numerator, pooled.denominator, separate.numerator, separate.denominator)
            assert next(data) == want, (u, k)
            count += 1
    assert count == 494 and next(data, None) is None
    assert sum(len(cells) for mates in edges.values() for _, cells in mates) == 866378
    print("Checked 494 histograms, 1,014 ordered pairs and 866,378 common faces.")


if __name__ == "__main__":
    verify_rates()
    verify_comparison()
    verify_experiment()
