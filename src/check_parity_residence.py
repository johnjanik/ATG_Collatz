"""Rational certificates, exhaustive two-bit transition tests and genuine-word counts."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, gcd, log2

from check_increments import read
from check_shared import PL, PU, DL, DU, logs, entropy


@cache
def majorant(z):
    # H2(x) as a function of v=2x(1-x) is concave. A tangent anywhere
    # in (0,1/2) works. Floating point selects a point, never a bound.
    lo, hi = 0., .5
    for _ in range(50):
        x = (lo+hi)/2
        if log2((1-x)/x) > float(z)*2*(1-2*x):
            lo = x
        else:
            hi = x
    x = F(min(499999000000, int(10**12*hi)+1), 10**12)
    assert 0 < x < F(1, 2)
    v = 2*x*(1-x)
    h = entropy(x, 0)
    a, b = logs((1-x)/x)
    m = 2*(1-2*x)
    return h-z*v+max(v*(z-a/m), (F(1, 2)-v)*(b/m-z))


def check_curve(c, kappa, intercept):
    # Interpolate the convex maximum F, then check the resulting quadratic
    # on the closed interval, including an interior minimum if present.
    n = 64
    up = [majorant(c*i/n) for i in range(n+1)]
    assert up[n] <= intercept
    for i in range(n//2):
        def slack(t):
            q = (F(i)+t)/n
            left = (1-t)*up[i]+t*up[i+1]
            right = (1-t)*up[n-i]+t*up[n-1-i]
            return intercept+2*kappa*q*(1-q)-q*left-(1-q)*right

        c0, mid, end = slack(0), slack(F(1, 2)), slack(1)
        # The two endpoint calls must also use rational q.
        assert isinstance(c0, F) and isinstance(end, F)
        a = 2*(c0+end-2*mid)
        b = end-c0-a
        assert min(c0, end) >= 0, (c, i)
        if a > 0 and -2*a < b < 0:
            assert 4*a*c0 >= b*b, (c, i)


def rates():
    assert PL*logs(3)[1] < 1 < PU*logs(3)[0]
    assert DL < entropy(PU, 1) < entropy(PL, 0) < DU
    n = 949950
    assert n < 10**6*DL
    a = F(724)-5*F("125.15")-F("14.9705")-F("42.5")
    sigma = F("125.15")-a
    assert a == F("40.7795") and sigma == F("84.3705")
    curves = set()
    found = {}
    for height, f, windows, s, k, z, u, mult, beta, delta in read("parity_residence"):
        assert (height, f) not in found and height in (0, 520)
        found[height, f] = beta, delta
        assert n > windows*(height+f+2)
        c, kappa, b = F(s, 8), F(k, 1000), F(z, 10**9)
        curves.add((c, kappa, b))
        u, mult = F(u, 10**6), F(mult, 10**9)
        assert 0 < u < 1 and 0 < mult
        k0 = -logs(4*PL*(1-PL))[1]/2
        b_lo = -logs(PU+(1-PU)*u)[1]
        b_hi = -logs(PL+(1-PL)*u)[0]
        a_lo = k0+(logs(2*u/(1+u))[0]-b_hi)/2
        assert b_lo >= kappa*mult and a_lo >= c*mult/2
        for rate, gain in ((beta, 0), (delta, F(delta, 1000))):
            t = a-F(rate, 1000)
            assert 0 < t < a
            charge = t-f-2+mult*(windows*t-n*b)
            assert charge-sigma-gain > F(".024")
    curves.update([(F(7), F(".501"), F(".000088107")),
                   (F(10), F(".501"), F(".000001378"))])
    for args in sorted(curves):
        check_curve(*args)
    assert len(found) == 44 and found[520, 410] == (12583, 11975)
    assert found[520, 555] == (130, 123) and found[0, 795] == (229, 220)
    print(f"Checked {2*len(found)} bounds and {32*len(curves)} quadratic intervals.")



def endpoint_tests():
    assert (1-DL)*10**6-410+520 < 50155
    assert ((1-DL)*10**6-410)*PU < 31500
    for z, c, r, w, extra, goal in (
        (F(".000001378"), 10, F(".1"), F(".3"), F(".1"), F(".825")),
        (F(".000088107"), 7, 1, 3, 3, F("12.583")),
    ):
        assert 50155*z+c*r/2+F(".501")*w+extra < goal
    for a, goal in ((F(".01"), F(".705")), (F(".18"), F("10.426"))):
        assert 31500*entropy(a/31500, 0)+100310*entropy(a/50155, 0) < goal
    for x, limit in ((".347", ".825"), ("5.292", "12.583")):
        assert F(3, 2)*logs(3)[1]*F(x) < F(limit)
    print("Verified the terminal entropy, odd-position and carry cutoffs.")


def transition_tests():
    n = 9
    size = 2**n
    words = []
    for x in range(size):
        y, w = x, 0
        for i in range(n):
            bit = y % 2
            w += bit << i
            y = (y*(1+2*bit)+bit)//2
        words.append(w)
    assert len(set(words)) == size
    p, u = F(63, 100), F(982474, 10**6)
    checks = equal = 0
    for z in range(size):
        hist = Counter()
        for x, a in enumerate(words):
            b = words[(x+z) % size]
            d = a^b
            # For each possible change of the current input bit test the
            # predicted disagreement one step later, using literal orbits.
            odd = w = 0
            for j in range(n):
                odd ^= (d >> j) & 1
                w += odd
                if j+1 < n and not ((x >> j) & 1):
                    t = x+(1 << j)
                    other = words[t]^words[(t+z) % size]
                    assert (other^d) % (1 << (j+1)) == 0
                    assert ((other^d) >> (j+1)) & 1 == odd
                    checks += 1
            if a.bit_count() == b.bit_count():
                assert not odd
                hist[a.bit_count(), d.bit_count()//2, w] += 1
                equal += 1
        # Sum the lower leaf weights at all equal-weight leaves at this offset.
        mass = sum(cnt*p**k*(1-p)**(n-k)*(u/(2*p*(1-p)*(1+u)))**t
                   / (p+(1-p)*u)**(w-t) for (k, t, w), cnt in hist.items())
        assert mass <= 1
    assert checks == (n-1)*size**2//2 and equal == comb(2*n, n)
    print(f"Checked {checks:,} two-lift comparisons and {equal:,} equal-weight leaves.")


def proximity():
    from check_divisor_lists import forbidden, literal_tables
    tables, points = literal_tables()
    blocked = forbidden()
    edges = defaultdict(list)
    # Reconstruct the directed graph without the archived step code.
    for u, v in combinations(sorted(points), 2):
        cells = tables[u] & tables[v]
        if not cells:
            continue
        p, q = points[u], points[v]
        if any(a*p[0]+b*q[0] in bad for (a, b), bad in blocked.items()):
            continue
        g = gcd(*(x-y for x, y in zip(p, q)))
        assert g == abs(p[0]-q[0]) and g % 3**16 == 0
        edges[u].append((v, g, cells))
        edges[v].append((u, g, cells))
    assert len(edges) == 38 and sum(map(len, edges.values())) == 1014
    saved = iter(read("terminal_proximity"))
    counts, sums = Counter(), Counter()
    inc, unconditional = Counter(), Counter()
    for u, mates in sorted(edges.items()):
        n = len(mates)
        support = defaultdict(list)
        for i, (_, g, cells) in enumerate(mates):
            for cell in cells:
                support[cell].append(i)
        hist = Counter(tuple(ix) for ix in support.values())
        overlap = defaultdict(F)
        posterior = defaultdict(F)
        # Kernel of the one-face conditional resampling rule.
        for ix, mult in hist.items():
            law = {i: F(1, len(mates[i][2])) for i in ix}
            total = sum(law.values())
            for i, j in product(ix, repeat=2):
                overlap[i, j] += mult*min(law[i], law[j])
                posterior[i, j] += mult*law[i]*law[j]/total
        assert sum(posterior.values()) == n
        # Decode the last odd positions directly. The common initial 11
        # bits cancel, as do the 13 final ones and the three in the ending.
        def positions(x):
            return [j+11 for j in range(12, -1, -1) if (x >> j) & 1]
        rs = {}
        for s in range(16, 32):
            m = 3**s
            for v, g, _ in mates:
                sign = 1 if points[v][0] > points[u][0] else -1
                delta = sum((2**b-2**a)*3**j for j, (a, b) in
                            enumerate(zip(positions(u), positions(v)), 16) if j < s)
                rs[v] = delta*sign*pow(2**56, -1, m) % m
                assert rs[v] == g % m
            if s < 31:
                # Read the next digit directly from A*g. Reconstruct the
                # incoming carry separately by a partial integer sum.
                colors = []
                for v, g, _ in mates:
                    sign = 1 if points[v][0] > points[u][0] else -1
                    xy = list(zip(positions(u), positions(v)))
                    raw = sign*sum((2**b-2**a)*3**j for j, (a, b) in enumerate(xy,16) if j < s)
                    carry = raw//m % 3
                    odd = 0
                    if s < 25:
                        a, b = xy[s-16]
                        odd = sign*((-1)**b-(-1)**a) % 3
                    digit = ((2**56*g)//m) % 3
                    assert (carry+odd) % 3 == digit
                    colors.append((rs[v], carry, odd, digit))
                for (r, c, o, d), (t, e, a, b) in product(colors, repeat=2):
                    if r != t:
                        continue
                    inc[s, 0] += 1
                    unconditional[s, 0] += F(1, n*1014)
                    if c != e or o != a:
                        mode = 3 if d == b else 1 if o == a else 2 if c == e else 4
                        inc[s, mode] += 1
                        unconditional[s, mode] += F(1, n*1014)
            near = same = disjoint = 0
            low = common = F(0)
            for i, j in product(range(n), repeat=2):
                v, g, _ = mates[i]
                w, h, _ = mates[j]
                delta = abs(g-h)
                # Enumerate the maximal smooth divisor by taking a gcd.
                close = delta < 3**(31-s)*gcd(delta, 6**50)
                near += close
                if rs[v] != rs[w]:
                    continue
                assert close and 0 <= overlap[i, j] <= 1
                same += 1
                disjoint += overlap[i, j] == 0
                low += overlap[i, j]/n**2
                common += posterior[i, j]/n
            assert low <= F(same, n*n) <= common
            assert next(saved) == (u, s, n, near, same, disjoint,
                                   round(10**6*low), round(10**6*common))
            counts[s, "disjoint"] += disjoint
            counts[s, "over"] += common > F(near, n*n)
            for col, val in enumerate([low, F(same, n*n), F(near, n*n), common]):
                sums[s, col] += n*val/1014
    assert next(saved, None) is None
    assert counts[31, "disjoint"] == 4 and counts[31, "over"] == 37
    assert tuple(round(sums[31, col]*10**5) for col in range(4)) == (3776,3817,3817,12442)
    seq = list(read("ternary_increments"))
    assert len(seq) == 15
    running = F(1)
    for s, record in enumerate(seq, 16):
        numbers = [inc[s, i] for i in range(5)]
        probs = [unconditional[s, i] for i in range(5)]
        delta = 1-(sums[s+1, 1]/sums[s, 1])
        assert running == probs[0] == sums[s, 1]
        assert 0 <= delta <= F(2, 3)
        assert delta*running == probs[1]+probs[2]+probs[4]
        assert record == (s, *numbers, *(round(x*10**9) for x in (*probs, delta)))
        running *= 1-delta
    assert running == sums[31, 1] and inc[21, 3] == 392
    print("Verified 608 terminal distributions and 15 signed carry increments.")


if __name__ == "__main__":
    rates()
    endpoint_tests()
    transition_tests()
    proximity()
