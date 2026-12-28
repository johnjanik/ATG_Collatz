"""Integer checks of the quotient search and exact conditional moment identities."""
import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path

from check_aggregate_depth import WITNESSES, paths
from check_shared import DL, DU, PL, PU, kl, logs
from run_bin_occupancy import FIELDS, search

DATA = Path(__file__).resolve().parents[1] / "data"


def geometry(m, k, h):
    d = 3**k
    v = (d + k*d//(3 << m)) >> h
    g = 1
    while 3*g <= 2*v+1:
        g *= 3
    return d, g


def check_table():
    with (DATA / "bin_occupancy.csv").open() as f:
        assert next(f).strip() == FIELDS
        rows = [list(map(int, row)) for row in csv.reader(f)]
    assert [row[0] for row in rows] == list(range(1, 89))
    for m, k, h, target, a, w, g, labels, last, peak, nodes, largest, witness in rows:
        assert (target, a, w) == (4 if m == 52 else 12, 0, 0)
        d, width = geometry(m, k, h)
        assert d//3 < 2**m <= d and 1 <= g == width <= 81
        assert 250*(k+1) > 159*m
        den = k**k * (m-k)**(m-k)
        assert den << h <= m**m < den << (h+1)
        # Independently find the extrema by time/weight dynamic programming.
        bounds = {0: (0, 0)}
        for i in range(m):
            nxt = {}
            for t, (lo, hi) in bounds.items():
                for b in (0, 1):
                    if 3**(t+b) < 2**(i+1) or t+b > k:
                        continue
                    u, v = 3**b*lo+(b << i), 3**b*hi+(b << i)
                    old = nxt.get(t+b, (u, v))
                    nxt[t+b] = min(old[0], u), max(old[1], v)
            bounds = nxt
        low, high = bounds[k]
        assert low == d-2**k
        n = 0
        for nu in range(g):
            if g > 1 and nu % 3 == 0:
                continue
            r = (nu << (m+h)) % d
            n += (high-r)//d - (low-1-r-d+g)//d
        assert labels == n
        assert -1 <= last < m and 0 <= peak <= nodes
        assert (last < 0) == (nodes == 0)
        assert largest == 0 and witness == -1
    assert sum(row[10] for row in rows) == 494418541
    assert rows[51][7:11] == [48, 48, 96460, 1162118]
    assert rows[-1][7:11] == [740, 75, 11303357, 126800299]
    assert paths(0, 0, 52, 33) == 1857112329035
    for x, nu in WITNESSES:
        c, w = 0, 0
        for i in range(52):
            if x % 2:
                c, x, w = 3*c+(1 << i), 3*x+1, w+1
            x //= 2
            assert 3**w >= 1 << (i+1)
        assert w == 33
        assert divmod(c*pow(2, -101, 3**33) % 3**33, 9) == (530811401600430, nu)
    return rows


def replay_52():
    """Independent length-52 exclusion, branching on s itself.

    At address s = l + 2^i*t the remaining local link is d + G*t.
    Its parity fixes the next word bit without using an input orbit.
    """
    m, k, g = 52, 33, 9
    modulus, size = 3**k, 3**k//g
    powers = [3**i for i in range(k+1)]
    # From the end compute extremal *local* links by their first bit.
    bounds = [{} for _ in range(m+1)]
    bounds[m][k] = 0, 0
    for i in range(m-1, -1, -1):
        for w in range(k+1):
            if powers[w] < 1 << i:
                continue
            values = []
            if w in bounds[i+1]:
                values.extend(2*x for x in bounds[i+1][w])
            if w+1 in bounds[i+1]:
                values.extend(2*x+powers[k-w-1] for x in bounds[i+1][w+1])
            if values:
                bounds[i][w] = min(values), max(values)
    states = []
    for nu in (1, 2, 4, 5, 7, 8):
        base = (nu << 101) % modulus
        for j in range(-1, k+1):
            z = base+j*modulus
            if z <= bounds[0][0][1] and z+modulus-g >= bounds[0][0][0]:
                states.append((z, 0))
    assert len(states) == 48
    widths = Counter()

    def visit(i, last, incoming):
        if len(incoming) < 4 or last < 0:
            return
        live = []
        events = []
        for d, w in incoming:
            if w not in bounds[i]:
                continue
            a, b = bounds[i][w]
            lo, hi = max(0, -((d-a)//g)), min(last, (b-d)//g)
            if lo <= hi:
                live.append((d, w))
                events.extend(((lo, 1), (hi+1, -1)))
        if len(live) < 4:
            return
        overlap = 0
        for _, inc in sorted(events):
            overlap += inc
            if overlap >= 4:
                break
        else:
            return
        widths[i] += 1
        assert i < m
        for bit in (0, 1):
            nxt = []
            for d, w in live:
                c = d+g*bit
                if c & 1:
                    if w < k:
                        nxt.append(((c-powers[k-w-1])//2, w+1))
                else:
                    nxt.append((c//2, w))
            visit(i+1, (last-bit)//2, nxt)

    visit(0, size-1, states)
    assert (max(widths), max(widths.values()), widths.total()) == (48, 96460, 1162118)
    print("Independent length-52 search verified all 1,162,118 passing addresses.")


def direct(m, k, h, a, w):
    """Enumerate parity words. No quotient search or interval bounds."""
    d, g = geometry(m, k, h)
    inv = pow(2, -m-h, d)
    counts = Counter()

    def visit(i, t, c):
        if i == a and t != w:
            return
        if 3**t < 2**i or not (t <= k <= t+m-i):
            return
        if i == m:
            counts[c*inv % d // g] += 1
            return
        visit(i+1, t, c)
        visit(i+1, t+1, 3*c + (1 << i))

    visit(0, 0, 0)
    return counts


def compare(rows, compiled):
    trials = hits = 0
    for m, k, h, *_ in rows[:22]:
        for a, w in {(0, 0), (m//2, (m//2*k+m-1)//m)}:
            for dep in {h, max(h-3, 0)}:
                counts = direct(m, k, dep, a, w)
                d, g = geometry(m, k, dep)
                top = max(counts.values(), default=0)
                if dep == h and a == 0:
                    assert top < 12 and sum(counts.values()) == paths(0, 0, m, k)
                if compiled:
                    for target in {1, max(1, top), top+1}:
                        result = search(m, k, dep, target, a, w)
                        last, _, _, found, s = map(int, result.split(",")[-5:])
                        assert (last == m) == (top >= target)
                        assert found == (top if top >= target else 0)
                        if found:
                            assert 0 <= s < d//g
                            z = s*pow(2, -m-dep, d//g) % (d//g)
                            assert counts[z] == top
                            hits += top > 1
                        else:
                            assert s == -1
                        trials += 1
    if compiled:
        assert hits > 0
        print(f"Direct enumeration matched {trials} threshold searches ({hits} collision hits).")


def link(bits):
    c = 0
    for i, b in enumerate(bits):
        if b:
            c = 3*c + (1 << i)
    return c


def energy(mu, b):
    return sum(v**2 for v in mu.values())*b / F(sum(mu.values())**2)


def convolution(mu, nu, b):
    counts = Counter()
    for x, u in mu.items():
        for y, v in nu.items():
            counts[(x+y) % b] += u*v
    return counts


def check_cascade(m, k, h, cuts):
    """Compare the block formula with full words, including nonunit low bins."""
    d, g = geometry(m, k, h)
    inv = pow(2, -m-h, d)
    blocks = []
    for (i, u), (j, v) in zip(cuts, cuts[1:]+[(m, k)]):
        opts = []
        for word in product((0, 1), repeat=j-i):
            if sum(word) != v-u:
                continue
            if all(3**(u+sum(word[:l])) >= (1 << (i+l)) for l in range(1, len(word)+1)):
                opts.append(word)
        assert opts
        blocks.append(opts)
    words = [sum(x, ()) for x in product(*blocks)]
    bins = Counter(inv*link(x) % d // g for x in words)
    size = d//g
    ratios = {z: {t: F(1) for t in (2, 7)} for z in bins}
    for i, (a, u) in reversed(list(enumerate(cuts))):
        low = 3**(k-u)//g
        groups = defaultdict(Counter)
        if i:
            prev, prev_w = cuts[i-1]
            b = 3**(u-prev_w)
            mu = Counter((inv*link(x) << prev) % b for x in blocks[i-1])
            for parts in product(*blocks[i:]):
                y = (inv*link(sum(parts, ())) << a) % d
                groups[y % 3**(k-u)//g][y//3**(k-u) % b] += 1
        else:
            # End after the first trits have all been revealed.
            assert low == size
            break
        for c, eta in groups.items():
            row = convolution(mu, eta, b)
            actual = Counter()
            for z, n in bins.items():
                if z % low == c:
                    actual[z//low % b] += n
            assert {x: F(n, sum(row.values())) for x, n in row.items()} == {
                x: F(n, sum(actual.values())) for x, n in actual.items()}
            assert energy(row, b)**2 <= (energy(convolution(mu, mu, b), b)
                                         *energy(convolution(eta, eta, b), b))
            for t in (2, 7):
                moment = F(b**(t-1)*sum(n**t for n in row.values()), sum(row.values())**t)
                for z in bins:
                    if z % low == c:
                        ratios[z][t] *= moment
    low = 3**(k-cuts[-1][1])//g
    roots = Counter(z % low for z in (inv*link(x) % d // g for x in words))
    for t in (2, 7):
        first = F(low**(t-1)*sum(n**t for n in roots.values()), len(words)**t)
        assert sum(F(size**(t-1)*n**t, len(words)**t) / (ratios[z][t]*first)
                   for z, n in bins.items()) == 1


    if m == 20:
        expected = {13: ((388, 1), (188, 1), (50, 2)), 14: ((188, 2), (48, 2), (0, 3))}
        for dep, results in expected.items():
            for denom, result in enumerate(results, start=2):
                assert check_pruning(m, k, dep, cuts, blocks, words, F(1, denom)) == (570, *result)


def check_pruning(m, k, h, cuts, blocks, words, threshold):
    """Filter whole words and separately propagate suffix lists and path masses."""
    d, g = geometry(m, k, h)
    inv = pow(2, -m-h, d)
    pairs = Counter(divmod(inv*link(x) % d, g) for x in words)
    before = pairs.copy()
    suffixes = blocks[-1]
    low = 3**(k-cuts[-1][1])//g
    assert low >= 1
    counts = Counter()
    for (z, nu), n in pairs.items():
        counts[z % low] += n
    law = {c: F(n, len(words)) for c, n in counts.items()}
    kept = dict.fromkeys(law, F(1))
    losses = Counter()
    for i in range(len(cuts)-1, 0, -1):
        a, u = cuts[i]
        prev, v = cuts[i-1]
        b = 3**(u-v)
        mu = Counter((inv*link(x) << prev) % b for x in blocks[i-1])
        pool = defaultdict(list)
        for t in suffixes:
            y = (inv*link(t) << a) % d
            pool[y//g % low].append((y % g, y//g//low % b, t))
        nxt, fractions, suffixes = {}, {}, []
        for c, entries in pool.items():
            local = Counter(nu for nu, _, _ in entries)
            whole = Counter()
            for (z, nu), n in pairs.items():
                if z % low == c:
                    whole[nu] += n
            assert {u: F(n, local.total()) for u, n in local.items()} == {
                u: F(n, whole.total()) for u, n in whole.items()}
            while local:
                bad = [u for u in local if local[u] > threshold*local.total()]
                if not bad:
                    break
                u = min(bad)
                del local[u]
                for z, nu in list(pairs):
                    if z % low == c and nu == u:
                        losses[i] += pairs.pop((z, nu))
            if not local:
                continue
            eta = Counter(t for nu, t, _ in entries if nu in local)
            row = convolution(mu, eta, b)
            for t, n in row.items():
                nxt[c+t*low] = law[c]*n/row.total()
                fractions[c+t*low] = kept[c]*local.total()/len(entries)
            suffixes.extend(x+t for nu, _, t in entries if nu in local for x in blocks[i-1])
        low *= b
        law, kept = nxt, fractions
    assert pairs == Counter(divmod(inv*link(t) % d, g) for t in suffixes)
    assert before.total() == pairs.total()+losses.total()
    assert sum(law.values()) <= 1
    bins = Counter(z for z, _ in pairs.elements())
    assert bins.keys() == law.keys()
    assert all(F(n, len(words)) == law[z]*kept[z] for z, n in bins.items())
    return len(words), pairs.total(), len(losses)



def check_decoder():
    """Seven distinct genuine words at reduced depth, with both groupings."""
    m, k = 20, 13
    cuts = [(0, 0), (4, 3), (7, 5)]
    blocks = []
    for (i, u), (j, v) in zip(cuts, cuts[1:]+[(m, k)]):
        blocks.append([x for x in product((0, 1), repeat=j-i) if sum(x) == v-u
                       and all(3**(u+sum(x[:l])) >= 1 << (i+l) for l in range(1, j-i+1))])
    assert list(map(len, blocks)) == [2, 2, 331]
    for h, expected in ((8, 11), (9, 7)):
        d, g = geometry(m, k, h)
        inv = pow(2, -m-h, d)
        bins = defaultdict(list)
        for parts in product(*blocks):
            word = sum(parts, ())
            bins[inv*link(word) % d // g].append(word)
        top = max(bins.values(), key=len)
        assert len(top) == expected
        seven = top[:7]
        for l, i in ((1, 2), (0, 1), (0, 2)):
            prev, v = cuts[l]
            a, u = cuts[i]
            b = 3**(u-v)
            options = [sum(x, ()) for x in product(*blocks[l:i])]

            def digit(x):
                return (inv*link(x) << prev) % b

            hist = Counter(map(digit, options))
            observed = [digit(word[prev:a]) for word in seven]
            translated = sum(prod(hist[(x+j) % b] for x in observed) for j in range(b))
            # Directly test the quotient of every block tuple appended to
            # the actual suffixes, with no common-translation formula.
            choices = [[((inv*link(x+word[a:]) << prev) % 3**(k-v))//g
                        for x in options] for word in seven]
            actual = sum(len(set(row)) == 1 for row in product(*choices))
            assert actual == translated > 0



def margins():
    assert PL < 1/logs(3)[1] < 1/logs(3)[0] < PU
    assert kl(PU, F(".6309297"))*10**6 < F(".0000001")
    s = F(724)-F("14.9705")-F("42.5")
    cap = F("125.15")
    assert s == F("666.5295") and s/6 == F("111.08825")
    assert 6*cap-s == F("84.3705") and 7*cap-s == F("209.5205")
    assert s-5*cap == F("40.7795")
    assert (1-DU)*4200 > cap+F("84.3705")
    assert (1-DU)*815 > F("40.77")
    assert 1+PU*logs(F(6309297, 3690703))[1] < F("1.489")
    assert logs(3)[1] < F("1.585") and DL > F(".949955")
    assert F("76.40143")-60*(1-DL+F("1.489")*F(".585")) > 21
    assert F("76.40143")-2*(500*(1-DL)+5*F("1.489")) > 11
    assert PU*logs(PU/(1-PU))[1] < F(".489")
    tail = DU*(1-DL)+F(".00052")*(DU+F(".489"))
    assert DL+s/10**6-7*tail > F(".612604")
    assert s-5*cap-8*5 == F(".7795")
    assert 6*111-s == -F(".5295") and 4*20+20 == 110-10
    assert 2*(s-5*cap)-F("5.324")*DU-4*F(".0000001") > F("76.50143")


if __name__ == "__main__":
    margins()
    if "--compiled" in sys.argv:
        replay_52()
    check_decoder()
    table = check_table()
    compare(table, "--compiled" in sys.argv)
    check_cascade(16, 11, 14, [(0, 0), (4, 3), (8, 6), (11, 7)])
    check_cascade(20, 13, 14, [(0, 0), (4, 3), (8, 6), (12, 8)])
    print("Checked bin geometry, length-52 witnesses, conditional moments, six pruning cases, seven-word translations and margins.")
