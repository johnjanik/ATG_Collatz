"""Independent checks of the three-slot carry estimates and finite examples."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, gcd

from check_carry_windows import graph
from check_collision_energy import link, minimum
from check_divisor_lists import literal_tables
from check_increments import read
from check_separated import categories, odd, shifted
from check_shared import PL, PU, DL, entropy, logs
from check_stride import CUTS, pieces


def constants():
    assert PL*logs(3)[1] < 1 < PU*logs(3)[0]
    assert DL < entropy(PU, 1)
    assert (1-DL)*10**6*PU < 31576 and 31576 + 2*PU < 32850
    a = 724-5*F('125.15')-F('14.9705')-F('42.5')
    sigma = F('125.15')-a
    assert a == F('40.7795') and sigma == F('84.3705')
    r = (1-PL)**2
    # Moment of 7^((Q-7)+) under the independent parity word.
    assert 7*r < 1
    cost = 32850*logs(1+6*r**8/(1-7*r))[1]
    assert cost < F('.73')
    price = logs(F(72, 71))[1]
    alpha = logs(72)[1] + 7*price
    c = F('11.16')
    assert 2*c*(1-F('.0001')) - alpha > 16
    for l, u, up, lo in [('.0001', '.01', '21.05', '22.09'), ('.01', '.25', '14.40', '16.74'),
                         ('.25', '.5', '9.56', '11.16')]:
        assert entropy(F(l), 1)/F(l)+alpha < F(up) < F(lo) <= 2*c*(1-F(u))
    # Lower partial sums for exp(1) and 2 atanh(1/3) = ln(2).
    exp1 = sum(F(1, factorial(j)) for j in range(9))
    ln2 = 2*sum(F(1, (2*j+1)*3**(2*j+1)) for j in range(6))
    assert 8/(exp1*ln2)**2 < F('2.26') and 4*F('2.26') < 10
    assert 2+alpha < c
    slope = price/logs(7)[0]
    overhead = logs(1+F(1, 65536))[1]*32850+slope*(sigma+cost)
    assert slope < F('.0072') and overhead < F('1.34')
    assert a-c-F('1.34') > F('28.27') and a-3*(c+F('1.34')) > F('3.27')
    assert (a-3*F('1.34'))/c > F('3.29')
    assert (a-3*F('1.34'))/c-1 > F('2.29')
    z = F('.001')
    err = 4*z/logs(F('1.1'))[0]
    h = 31576*entropy(err/31576, 1)
    assert h < F('.626')
    for slots, limit in [(1, F('27.65')), (3, F('2.65'))]:
        assert slots*(c+F('1.34')+F('.0072')*z)+h+limit+z < a
    print('Certified carry entropy bounds, overhead', float(overhead), 'slope', float(slope))


def targets():
    # A negative sign is represented by the trit 2. Try each physical
    # exclusion separately. The pivot has sign values 0 and s.
    checks = 0
    for s, x, y, z, o, d in product((1, 2), *[range(3)]*5):
        prior = (x+s) % 3  # carry when the pivot exclusion is x
        cells = [(a, (prior+a) % 3) for a in (0, s)]
        valid = [(b, v) for b, v in cells if v not in (y, z) and (o == b or v == d)]
        aligned = o in (0, s) and x == y == z == (o+d+s) % 3
        assert (len(valid) == 2) == aligned
        if aligned:
            assert sorted((b == o, v == d) for b, v in valid) == [(False, True), (True, False)]
        checks += 1
    print('Verified', checks, 'trit cases for the forced triple.')


def signs_and_digits(x, y, direction, shift):
    # Read every slot directly from whole links. Accumulate the exact
    # numerator through the odd rank at which each slot reads a trit.
    k, m = 33, 52
    q = abs(shift)*3**13
    readings = []
    for old, new, v in zip(x, y, direction):
        if shift < 0:
            v = -v
        h = 0
        while v % 3 == 0:
            h += 1
            v //= 3
        terms = [(1 << a)-(1 << b) for a, b in zip(odd(new), odd(old))]
        assert (link(new)-link(old)-(2**(m+4)*q*v*3**h)) % 3**k == 0
        hist = []
        for j in range(k-h):
            s = j+h
            residue = (2**(m+4)*q) % 3**j
            num = sum(3**r*t for r, t in enumerate(terms[:s]))-residue*v*3**h
            carry, rem = divmod(num, 3**s)
            assert not rem
            d = (2**(m+4)*q)//3**j % 3
            c, o = (t*pow(v, -1, 3) % 3 for t in (carry, terms[s]))
            assert (c+o) % 3 == d
            hist.append((o, d, c))
        readings.append(hist)
    return readings


def peel(mask):
    mask = set(mask)
    while True:
        h = Counter(x for x, y in mask)
        w = Counter(y for x, y in mask)
        keep = {(x, y) for x, y in mask if h[x] >= 6 and w[y] >= 6}
        if mask == keep:
            return mask
        mask = keep


def rectangles(core):
    return {(i, r, s) for i, pair in enumerate(combinations(range(7), 2))
            for r, s in set.intersection(*(core[x, y] for x, y in product(range(2), pair)))}


def signed_test(shared, p, q, v):
    # For each signed zero-sum equality, shared coefficients must vanish,
    # private coefficients cancel by slot, and their form annihilate v.
    pts = shared+p+q
    assert len(set(pts)) == len(pts)
    sums = {}
    for bits in product((0, 1), repeat=len(pts)):
        label = sum(bits), sum(a*b for a, b in zip(bits, pts))
        profile = (bits[:6], tuple(a+b for a, b in zip(bits[6:9], bits[9:])),
                   sum(a*b for a, b in zip(bits[9:], v)))
        assert sums.setdefault(label, profile) == profile


def examples():
    rows = list(read('triple_forks'))
    assert len(rows) == 12
    # Only shared phases, layer words and integer directions are inputs.
    sixes = [
        (295567, 412367, 572320, 1575191, 1578758, 2597855),
        (3337601902, 3337652189, 3337925375, 3338191427, 3338561620, 3339307531),
        (3212521738, 3212645672, 3213734849, 3214487894, 3214827593, 3215853824)]
    d, g = 3**33, 3**31
    inv = pow(2**56, -1, d)
    aa, bb, pool, rr, ss = [list(pieces(*p)) for p in CUTS]
    phase = {(link(x << 11)*3**13*inv % d)//3**13: x for x in pool}
    assert len(phase) == 11433
    for case, six in enumerate(sixes, 1):
        v = (3, 1, 1) if case == 3 else (1, 1, 1)
        pivot = v.index(1)
        current = rows[4*case-4:4*case]
        words = [row[3:6] for row in current]
        assert all(w in pool for triple in words for w in triple)
        middle = [phase[t] for t in six] + [x for triple in words for x in triple]
        assert len(set(middle)) == 18
        raw = [defaultdict(set) for i in range(4)]
        for (i, a), (j, b) in product(enumerate(aa), enumerate(bb)):
            for (u, tail), (w, end) in product(enumerate(rr), enumerate(ss)):
                outer = a+(b << 4)+(tail << 31)+(end << 42)
                labels = [link(outer+(t << 11))*inv % d//g for t in middle]
                if len(set(labels[:6])) > 1:
                    continue
                for l in range(4):
                    if all(x == labels[0] for x in labels[6+3*l:9+3*l]):
                        raw[l][i, j].add((u, w))
        keys = list(product(range(2), range(7)))
        core = [{t: peel(z[t]) for t in keys} for z in raw]
        faces = list(map(rectangles, core))
        common = set.intersection(*faces)
        together = rectangles({t: peel(set.intersection(*(z[t] for z in raw))) for t in keys})
        assert together and together <= common
        ci, tail_row, tail_column = min(together)
        bb_pair = list(combinations(bb, 2))[ci]
        for a, b in product(aa, bb_pair):
            outer = a+(b << 4)+(rr[tail_row] << 31)+(ss[tail_column] << 42)
            full = [outer+(t << 11) for t in middle]
            assert all(minimum(t, 52) == 0 and t.bit_count() == 33 for t in full)
            assert len({link(t)*inv % d//g for t in full}) == 1
            labels = [link(t)*inv % d % g for t in full]
            triples = [labels[6+3*l:9+3*l] for l in range(4)]
            assert all(t == sorted(t) for t in triples)
            for triple in triples[1:]:
                signed_test(labels[:6], triples[0], triple, v)
            layers = [full[6+3*l:9+3*l] for l in range(4)]
            prior = [next(i for i, e in enumerate(zip(odd(x), odd(y))) if e[0] != e[1])
                     for x, y in zip(layers[2], layers[3])]
            j = prior[pivot]
            # In the three-partner subpopulation the reference is outside
            # the pivot prefix. The two conditional auxiliary laws are atoms.
            assert odd(layers[1][pivot])[:j] != odd(layers[2][pivot])[:j]
            pasts = [tuple(odd(t)[:j+int(abs(w) == 3)] for t, w in zip(layer, v))
                     for layer in layers[2:]]
            assert (pasts[0] == pasts[1]) == (case == 1)
            for t, w in enumerate(v):
                if prior[t] < j+int(abs(w) == 3):
                    x, y = (odd(layer[t])[prior[t]] for layer in layers[2:])
                    assert x != y and (x-y) % 2 == 0
            traces = []
            for t, row in enumerate(current):
                assert row[:2] == (case, t)
                gaps = [y-x for x, y in zip(triples[0], triples[t])]
                assert gaps == [row[2]*z*3**13 for z in v]
                assert gcd(*gaps) == abs(row[2])*3**13
                assert row[6:16] == (sum(map(len, raw[t].values())),
                                     sum(map(len, core[t].values())), len(faces[t]),
                                     len(faces[t] & faces[0]), len(common), len(together), j, *prior)
                trace = signs_and_digits(layers[0], layers[t], v, row[2])
                assert row[16:19] == tuple(h[j][2] for h in trace)
                traces.append(trace)
            ref = [h[:2] for h in traces[1][pivot]]
            s = (-1)**odd(layers[0][pivot])[j] * (1 if current[2][2] > 0 else -1)
            target = (s+sum(ref[j])) % 3
            for t, row in enumerate(current):
                hist = [h[:2] for h in traces[t][pivot]]
                assert row[19:21] == (target, hist[j][1])
                if t == 0:
                    assert row[21:] == (-1,)*4
                    continue
                result = categories(hist, ref)
                assert row[21:] == ('QCLN'.index(result[j]), *(result.count(c) for c in 'LCN'))
                if t > 1:
                    assert 'N' not in result and 'L' in result and 'C' in result
            assert {current[2][21], current[3][21]} == {1, 2}
        print('Checked all four corners of a common face in case', case, 'among', len(common))


def graph_check():
    # Reconstruct the posterior from literal face sets and compare every
    # possible next digit against every permitted reference cell directly.
    tables, _ = literal_tables()
    rows = graph()
    counts = [Counter() for _ in range(9)]
    # Both rational endpoint sums must round to the generator's result.
    bounds = {}
    info = [[Counter(), Counter()] for _ in range(9)]
    for u, row in rows.items():
        unit = F(1, 1014*len(row))
        support = {v: tables[u] & tables[v] for v, _, _ in row}
        weights = {v: F(1, len(s)) for v, s in support.items()}
        paths = {v: shifted(u << 11, v << 11, sign, 17, d) for v, sign, d in row}
        chosen = {}
        for v, ref in paths.items():
            chosen[v] = set()
            for y, history in paths.items():
                word = categories(history, ref)
                if 'C' in word and 'L' in word and 'N' not in word:
                    chosen[v].add(y)
        faces = defaultdict(list)
        for v, sign, d in row:
            for f in support[v]:
                faces[sign, f].append(v)
        for group, multiplicity in Counter(map(tuple, faces.values())).items():
            if len(group) < 2:
                continue
            step = unit*multiplicity
            for j in range(9):
                out = counts[j]
                earlier = defaultdict(list)
                for v in group:
                    earlier[tuple(odd(v)[:j])].append(v)
                forks = []
                for prefix, ids in earlier.items():
                    # Each alternative is a genuine linked triple. The
                    # first 16 positions are equal within each matched slot.
                    cells = defaultdict(set)
                    for v in ids:
                        cells[paths[v][j]].add(v)
                    if len(cells) == 2:
                        (c, left), (d, right) = cells.items()
                        assert c[0] != d[0] and c[1] != d[1]
                        low = min(sum(weights[y] for y in side) for side in (left, right))
                        forks.append((prefix, c, d, low, left, right))
                if not forks:
                    continue

                def both(c, d, r):
                    # Test direct agreement in sign or digit for both cells.
                    o, h = paths[r][j]
                    return (c[0] == o or c[1] == h) and (d[0] == o or d[1] == h)

                def coarser(prefix, a):
                    positions = (14,)+prefix
                    i = j-a-1
                    return tuple(positions[t]-positions[t+1] if t != i else
                                 (positions[t]-positions[t+1]) % (2*3**a)
                                 for t in range(j))

                for prefix, c, d, low, left, right in forks:
                    out[6] += step*len(row)*low
                    for ref, allowed in chosen.items():
                        if not both(c, d, ref):
                            out[5] += step*low
                            continue
                        passing = []
                        for k, length in enumerate((1, 2, 4, 9)):
                            cut = max(0, j-length+1)
                            hit = total = F(0)
                            for p, e, f, l, *_ in forks:
                                if prefix[:cut] != p[:cut]:
                                    continue
                                for r in paths:
                                    if paths[r][:cut] == paths[ref][:cut]:
                                        total += l
                                        if both(e, f, r):
                                            hit += l
                            if hit*10 >= total*9:
                                passing.append((k, hit == total))
                                # Direct check using all original key histories.
                                def peak(w):
                                    cells = [sum(h[j]) % 3 for h in paths.values()
                                             if h[:cut] == paths[w][:cut]]
                                    return max(cells.count(t) for t in range(3))*10 >= 9*len(cells)

                                if not peak(next(iter(left))):
                                    assert peak(ref)
                                    population = sum(weights[t] for t in left | right)
                                    out[15+2*k] += step*population
                                    out[16+2*k] += step*low
                                    x = low/population
                                    if x not in bounds:
                                        bounds[x] = [entropy(x, side) for side in (0, 1)]
                                    for side in (0, 1):
                                        info[j][side][k] += step*population*bounds[x][side]
                        a = sum(weights[y] for y in left & allowed)
                        b = sum(weights[y] for y in right & allowed)
                        if not a*b:
                            continue
                        assert both(c, d, ref)
                        mass = step*2*a*b/(a+b)
                        out[0] += step*(a+b)
                        out[1] += mass
                        ok = [all(both(e, f, ref) for p, e, f, *_ in forks
                                  if coarser(p, t) == coarser(prefix, t)) for t in range(j)]
                        for k, tests in enumerate((ok[:1], ok[:2], ok), 2):
                            if all(tests):
                                out[k] += mass
                        for k, exact in passing:
                            if exact:
                                out[7+2*k] += mass
                            out[8+2*k] += mass
    old = list(read('triple_weights'))
    assert len(old) == len(counts)
    for j, out in enumerate(counts):
        assert old[j][:24] == (16+j, *(round(out[k]*10**9) for k in range(23)))
        for side in (0, 1):
            assert old[j][24:] == tuple(round(info[j][side][k]*10**9) for k in range(4))
    for k in range(4):
        estimates = [sum(d[side][k] for d in info) for side in (0, 1)]
        assert round(estimates[0], 9) == round(estimates[1], 9)
        print('Certified T for length', (1, 2, 4, 9)[k], float(estimates[0]))
    totals = [sum(c[k] for c in counts) for k in range(23)]
    assert totals[11] == totals[12] == totals[14] == 0
    assert all(2*totals[k+1] <= totals[k] for k in range(15, 23, 2))
    for k, limit in [(15, '0.08962685'), (17, '0.02032384'), (19, '0.00037371')]:
        h, u = totals[k:k+2]
        assert all(round(h*entropy(u/h, side), 8) == F(limit) for side in (0, 1))
    assert totals[21] == totals[22] == 0
    print('Prior masses and errors', [float(x) for x in totals[15:]])
    print('Verified posterior switches and three-slot tests at all 38 first keys.')
    print('Mass and switch totals', *(float(x) for x in totals[:2]))
    print('Fractions passing', [round(float(totals[k]/totals[1]), 8) for k in [4, 7, 9, 11, 13]])


if __name__ == '__main__':
    constants()
    targets()
    examples()
    graph_check()
