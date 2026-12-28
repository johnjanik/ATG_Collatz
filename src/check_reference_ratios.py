"""Independent whole-word reference law, literal faces and ordered continuations."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt, lcm

from check_increments import read
from check_matched_carries import explicit
from check_quotient_faces import full_bins
from check_separated import odd
from check_shared import entropy, PL, PU, DL, DU, logs
from matched_carries import LINES
from partner_witness import CASE

PRICES = (2, 4, 8, 64, 1024, 0)
LENGTHS = (1, 2, 4, 8, 12)
UNIT = 10**30


def score(pools, prob, cells, past, j):
    # Form actual ordered pairs of labels at every full face with a common past.
    ans = Counter()
    for ids, mult in pools.items():
        reach = Counter()
        for i in ids:
            reach[past[i][:j]] += prob[i]
        pairs = defaultdict(Counter)
        for i in ids:
            o, c = cells[i][j]
            if o:
                continue
            u = past[i][:j]
            for q in ids:
                s, d = cells[q][j]
                if not s or past[q][:j] != u:
                    continue
                assert (s+c) % 3 == d
                pairs[u][s, c] += prob[i]*prob[q]/reach[u]
        for length in LENGTHS:
            shortened = defaultdict(Counter)
            for u, v in pairs.items():
                shortened[u[:max(0, j+1-length)]].update(v)
            for node in shortened.values():
                total = sum(node.values())
                for (s, c), v in node.items():
                    for price in PRICES:
                        mass = max(0, v-price*(total-v)) if price else v*(v == total)
                        ans[length, price, s, c] += int(mass*mult*UNIT)
    return ans


def counters(local, lengths, path, bins, j, sizes, score0):
    # Conditional test by direct normalization of the four cells in each bin.
    t = len(path)
    for length, groups in lengths.items():
        for s, c in product((1, 2), range(3)):
            ok = {(0, (c+s) % 3), (s, c)}
            no = {i for i, x in path.items() if x[j] not in ok}
            if not no:
                continue
            miss = Counter()
            for i in no:
                miss.update(bins[i])
            den = sum(miss.values())
            for ids in groups.values():
                both, prefix = Counter(), Counter()
                for i in ids:
                    prefix.update(bins[i])
                    if i in no:
                        both.update(bins[i])
                v = len(ids)
                pm = sum(prefix.values())
                tests = []
                for z in miss:
                    if not prefix[z]:
                        continue
                    # Store greatest inverse threshold needed for each test.
                    from_y = (v*sizes[z]+t*prefix[z]-1)//(t*prefix[z])
                    local_miss = (sizes[z]+miss[z]-1)//miss[z]
                    improve = None
                    if both[z]:
                        x = both[z]*sizes[z]
                        improve = (miss[z]*prefix[z]+x-1)//x
                    tests.append((from_y, local_miss, improve, miss[z], prefix[z]))
                for price in PRICES:
                    r = price or 1 << 2200  # greater than all finite ratios here
                    p = sum(w for a, b, d, w, q in tests if a <= r)
                    q = sum(w for a, b, d, w, h in tests if d and d <= r)
                    g = sum(w for a, b, d, w, h in tests if d and max(a, d) <= r)
                    post = sum(h for a, b, d, w, h in tests if d and max(a, b, d) <= r)
                    fl = r*p < den
                    sl = r*q < den
                    coarse = r*g < den
                    fine = r*post < pm
                    except0 = price and fine and len(no.intersection(ids))*price >= 4*v
                    if not price:
                        assert fine == coarse == (not no.intersection(ids))
                    for k, event in enumerate((fl, sl, coarse and not (fl or sl),
                                               coarse, fine, fine, except0)):
                        if event:
                            local[length, price, k] += v*(score0[length, price, s, c]
                                                          if k == 5 else len(no))


def witness(paths, weights, sizes):
    ids = {i for i, p in paths.items() if p[:4] == ((0, 0), (0, 0), (1, 1), (1, 1))}
    assert ids == {-129797973, -116737290} and len(paths) == 19
    no = {i for i, p in paths.items() if p[7] not in ((0, 1), (1, 0))}
    miss, pre, both = Counter(), Counter(), Counter()
    for i in no:
        miss.update(weights[i])
    for i in ids:
        pre.update(weights[i])
        if i in no:
            both.update(weights[i])
    first = {z for z in miss if 2*19*pre[z] >= len(ids)*sizes[z]}
    second = {z for z in miss if pre[z] and 2*both[z]*sizes[z] >= miss[z]*pre[z]}
    assert first == {2, 3, 4, 6, 8} and second == {0, 1, 3, 5, 6, 7, 8}
    def mass(zs):
        return round(F(10**6*sum(miss[z] for z in zs), sum(miss.values())))
    assert list(map(mass, (first, second, first & second))) == [553161, 771895, 325056]


def check(index, example, data):
    words, graph, traces = explicit(example)
    whole = full_bins(example)
    pivot = example[2].index(1)
    past = {i: tuple(odd(w[pivot])) for i, w in words.items()}
    n = sum(len(r) for r in graph.values())
    totals = Counter()
    for base, row in graph.items():
        paths = {i: traces[base, i] for i in row}
        prob = {i: F(1, len(fs)) for i, fs in row.items()}
        denom = lcm(*(len(fs) for fs in row.values()))
        assert denom.bit_length() < 1000
        zcounts, sizes, faces = {}, Counter(), defaultdict(list)
        for i, values in row.items():
            freq = Counter()
            for f in values:
                faces[f, i > base].append(i)
                freq[whole[f]] += denom//len(values)
            sizes.update(freq)
            zcounts[i] = freq
        if index == 1 and base == 50193837:
            witness(paths, zcounts, sizes)
        pools = Counter(tuple(x) for x in faces.values() if len(x) >= 2)
        local = Counter()
        for j in range(12):
            scores = score(pools, prob, paths, past, j)
            parts = {}
            for length in LENGTHS:
                y = defaultdict(set)
                for i, series in paths.items():
                    y[series[:max(0, j+1-length)]].add(i)
                parts[length] = y
            counters(local, parts, paths, zcounts, j, sizes, scores)
        for key, val in local.items():
            totals[key] += F(val, len(row)*(UNIT if key[2] == 5 else 4))
    if index == 1:
        assert 50193837 in graph
    for length, inv in product(LENGTHS, PRICES):
        vals = [F(totals[length, inv, i]*10**12, 12*n) for i in range(7)]
        got = tuple(round(x) for x in vals)
        assert round(vals[5]+F(1, 10**9)) == got[5]
        assert got == data[index, length, inv], (index, length, inv, got)
        if inv == 0:
            assert got[3] == got[4]
            if length >= 8:
                assert totals[length, inv, 5] == 0
    print(f'Line {index} verified with {len(graph)} keys and {n} directed pairs.', flush=True)


def margins():
    # Constants of the prefix and quotient bound, in units of M.
    cap, size = F('125.15'), F('40.77')
    assert 1276-8*cap == F('274.8')
    loss = 552-size-(1276-8*cap)+6+2*cap
    assert loss == F('492.73') and loss+3*520 == F('2052.73')
    assert PL*logs(3)[1] < 1 < PU*logs(3)[0]
    assert DL < entropy(PU, 1) < entropy(PL, 0) < DU
    assert -logs(1-PU)[0] < F('1.439')
    j = (1-DL)*10**6
    assert j == F('50044.48') and DL*46863 > 44517
    assert 10**6*DL-8*(j+520)-441700 > 103739
    head = (9*DU-8)*j
    height = 9*F('1.439')-8
    assert head+height*520-21100+553 < 9532
    assert 2*head+(height-F('.4'))*520-43380+1106 < 15102
    a = 103739+724+size+F('274.8')
    high = a-2*(46863+cap)-9532-cap-300
    low = a-2*cap-2*15102-300-520
    assert high > 845 and low > 73504
    assert low-2*36000 > 800+25 and low-2*2100 > 69000+25
    assert 10**6*entropy(F(1, 10**6), 0)+logs(9)[1] < 25
    # Cartesian products of simultaneous returns, including the cost
    # of all choices of positions and extra conditional samples.
    small = F(1, 10**7)
    assert 10**6*(entropy(small, 0)+small*logs(6*9**3)[1]) < 4
    assert 4+2*17 < size and 4 < 5
    first = a-15102-100
    refs = a-2*15102-300-520
    for margin, q, roles, lower, bins in (
            (first-46863-cap, 1, 1, 42588, 42500), (high, 2, 2, 845, 800),
            (low-2*36000, 2, 2, 1504, 800), (low-2*2100, 2, 2, 69304, 69000),
            (first-32*(2100+cap), 32, 1, 18371, 17000),
            (refs-32*(2100+cap), 32, 2, 2549, 1800)):
        assert margin > lower > bins+4+17*q+5*(q-roles)
    print('Verified the prefix cutoff, return margins and simultaneous lists.', flush=True)


def costs(data):
    # For three graphs the older comparison summed the costs over 12
    # ranks in billionths of a bit. The new table averages over those ranks.
    old = {(a, b): row[5] for a, b, c, *row in read('matched_carries') if not c}
    shared = 0
    for (graph, length, inv), values in data.items():
        if inv:
            continue
        p = values[5]
        if not p:
            assert old.get((graph, length), 0) == 0
        else:
            small, large = (F(2*p+sign, 2*10**12) for sign in (-1, 1))
            # Outward enclosures for Phi, with the lower endpoint at
            # the larger rounded split and vice versa for the upper one.
            def phi(v, upper):
                t = (1-4*v)*10**36
                z = isqrt(t.numerator//t.denominator)
                x = (1-F(z+(not upper), 10**18))/2
                return entropy(x, 0 if upper else 1)
            if graph <= 3:
                bits = old[graph, length]
                assert 4*large < F(2*bits-1, 24*10**9)
                assert F(2*bits+1, 24*10**9) < phi(small, False)
            if graph == 4 and length == 4:
                assert 4*small > F('.0003225') and phi(large, True) < F('.001214')
        shared += (graph, length) in old
    assert shared == 15
    print('Checked the finite entropy bounds against 15 earlier costs and graph 4.', flush=True)


if __name__ == '__main__':
    margins()
    rows = list(read('reference_ratios'))
    data = {r[:3]: r[3:] for r in rows}
    assert len(rows) == len(data) == 120
    costs(data)
    for i, case in enumerate(LINES+(CASE,), 1):
        check(i, case, data)
