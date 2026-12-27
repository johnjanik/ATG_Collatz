"""Check projected moment certificates and the simultaneous collision example."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import ceil, comb, prod

from check_increments import read
from check_shared import DL, DU, PL, PU, entropy, kl, logs
from collision_arrays import BUNDLES, SHARED


def rates():
    tau = F("0.63088")
    etas = {2: 880681, 3: 3384619, 4: 9106600, 6: 50465868}
    costs = {2: F("1.31"), 3: F("4.94"), 4: F("13.21"), 6: F("72.91")}
    weights = [ceil(2**19 * (2*tau)**j * (2-2*tau)**(20-j)) for j in range(21)]
    assert max(weights) < 998244353
    assert sum(comb(20, j)*x*x for j, x in enumerate(weights)) < 998244353*3221225473
    rows = iter(read("collision_moments"))
    b = {}
    for r in range(24, 163, 6):
        for q in etas:
            terms = []
            for i in range(7):
                row = next(rows)
                assert row[:-1] == (q, 63088, 20, 162, 6, 32, 24, r, i)
                assert row[-1] > 0
                terms.append(F(row[-1], 2**(r + 42*q)))
            if r > 24:
                ratio = (2*(tau**2 + (1-tau)**2))**q/2
                terms[6] = min(terms[6], ratio**6*b[q])
            b[q] = F(ceil(2**96 * sum(terms)), 2**96)
    assert next(rows, None) is None
    for q, a in etas.items():
        eta = 1 + F(a, 10**12)
        assert b[q] < (eta-1)*eta**161
        assert 10**6 * (logs(eta)[1] + 2*q*max(kl(p, tau) for p in (PL, PU))) < costs[q]
    print("Verified 672 valuation sums and four binary growth rates.")
    return costs


def thresholds():
    rate = rates()
    assert PL * logs(3)[1] < 1 < PU * logs(3)[0]
    assert DL < entropy(PU, 1) and entropy(PL, 0) < DU
    assert F(".05268") < (1-DU)/DU
    assert (1-DL)/(DL-F("0.00052")) < F(".05271")
    # The combined coefficient of excess ones on early arcs is negative.
    tau = F(".63088")
    assert 0 < 24*logs(PU*(1-tau)/(tau*(1-PU)))[1] < 3*logs(PL/(1-PL))[0]
    a0 = -logs(1-PU)[0]
    scale = 10**6
    upperJ, lowerJ = scale*(1-DL), scale*(1-DU)
    for j, early, tail in [
        (0, (144641, 144360), (145345, 145044)),
        (1, (94634, 94390), (95422, 95083)),
        (2, (44628, 44569), (45662, 45301)),
    ]:
        assert lowerJ*j + F("83.27")-F("21.25")*j - 552-2*j-1560 > (-2029, 47992, 98013)[j]
        for is_tail, bounds in enumerate([early, tail]):
            if is_tail:
                corners = [(0, 0), (0, 520), (520, 0)]
                xi = F("-10.8")
            else:
                corners = [(0, 0), (0, 520*F(".05271"))]
                xi = 724*F(".05268")
            for e, z in corners:
                c = {q: u*(upperJ+e)/scale for q, u in rate.items()}
                A = lowerJ**2/scale + (1-a0)*e + z
                base = ((3-j)*upperJ + 1560 + 2*j + 552
                        - F("83.27") + F("21.25")*j - 3*A)
                phi = (8+j)*z + c[6] + (3*c[2], c[4]+c[2], c[6])[j]
                collision = base - xi + phi/2
                direct = base + (-F("288.997"),
                                 z+(c[6]-xi-4*F("288.997"))/5,
                                 2*z+c[3]-xi)[j]
                assert collision < bounds[0] and direct < bounds[1], (j, e, z)
    print("Verified both loss cutoffs in all three ranks, for counts and collisions.")


def mixed():
    # The mixed nine may discard one or two shared words. Both private
    # triples use the same carries as in a conserved family.
    for j, rate, cost in [(1, ".2476", 34080), (2, ".237", 63738)]:
        u = F(rate)
        L, f = 2*(j+1), j+2
        lp, lm = logs(1+u), logs(1-u)
        per_bit = (L*(PL*lp[0]+(1-PL)*lm[0])
                   - logs(1+(2**j-1)*u**4)[1] - f*(1-DL))
        assert 10**6*per_bit - 20*j*L*lp[1] - j*(20*j+19*520) > cost

    two_column = 34080 - 20*(1+4*logs(1+F(".2476"))[1])
    assert two_column > 34030
    private = ((20*F("633.62")+34030)/19 + F("125.15") - 1276 - 2*520)
    assert private > 267
    assert 2870-2*520 == 1830 and 267-F("125.15") > 141
    assert 1830-F("125.15") > 1704

    def predictor(n, u, height):
        u = F(u)
        rate = (PL*logs(1+u)[0] + (1-PL)*logs(1-u)[0]
                - logs(1+u*(2*PU-1)**n)[1])
        return 10**6*rate - 19*520 - 20*height*(1+logs(1+u)[1])

    assert predictor(2, ".2", 1) > 17580
    for n, tilt, count, cost in [(2, ".2", 2, 15085), (3, ".24", 9, 30972)]:
        assert predictor(n, tilt, 100) > cost
        assert F(19*1276-cost, 20) + 100*count < 658

    for j, missing, gain, volume, degree in [
        (1, 2, 34080, 2354, 1266),
        (2, 1, 63738, 4021, 2829),
        (0, 4, 34080, 2116, 1257),
        (0, 3, 17580, 1379, 395),
    ]:
        ell = F("83.27")-F("21.25")*j
        r = 724 + ell - 3*j - missing*F("125.15")
        v = (20*r+gain)/19
        d = v + missing*F("125.15") - ell - 1276
        assert v > volume and d > degree
        assert d == (gain+20*(724-3*j)-19*1276+ell-missing*F("125.15"))/19
        if j:
            assert d+ell > (1328 if j == 1 else 2870)
            assert ell-552+j*((1-DU)*10**6-3) > (49551 if j == 1 else 99571)
    assert 5*F(1328, 2) == 3320 and 5*2870 == 14350
    assert 10**6*(1-DL)+520 < 50565
    print("Verified mixed projections, affine exclusions and shared-history bounds.")


def link(w):
    return sum(2**i * 3**(w >> (i+1)).bit_count()
               for i in range(w.bit_length()) if w >> i & 1)


def minimum(w, n):
    return min(range(n+1), key=lambda i: 2**(n-i) * 3**(w % (1 << i)).bit_count())


def pin(words, n, k):
    """Enumerate admissible anchors. Decode translated links one bit at a time."""
    assert all(w.bit_count() == k and w < 2**n and minimum(w, n) == n for w in words)
    delta = [link(w)-link(words[0]) for w in words[1:]]
    powers = [3**i for i in range(k+1)]

    def fits(c):
        h = k
        for i in range(n):
            if powers[h] > (1 << (n-i)):
                return False
            if c & 1:
                if h == 0:
                    return False
                h -= 1
                c -= powers[h]
            c >>= 1
        return h == c == 0

    def visit(i, h, c):
        if powers[h] > 1 << (n-i):
            return
        if i == n:
            if all(fits(c+x) for x in delta):
                yield c
            return
        if h:
            yield from visit(i+1, h-1, c*3+(1 << i))
        if n-i > h:
            yield from visit(i+1, h, c)

    assert list(visit(0, k, 0)) == [link(words[0])]


def convolution_check(arrays):
    blocks = {}
    for a in arrays.values():
        blocks.setdefault(sum(a[0]), []).append(a)
        # Reconstruct the additive factors with the first P set to zero.
        q = [a[j][j] for j in range(3)]
        p = [q[0]-a[-i%3][i] for i in range(3)]
        assert all(a[(j-i)%3][(j+i)%3] == q[j]-p[i]
                   for i, j in product(range(3), repeat=2))

    def convolution(counters, total):
        x, y, z = counters
        return sum(((m-1)*(n-1)*max(0, z[tuple(total-u-v for u, v in zip(a, b))]-1))**2
                   for a, m in x.items() for b, n in y.items())

    for total, block in blocks.items():
        rows = [Counter(line) for line in zip(*block)]
        cols = [Counter(line) for line in zip(*(tuple(zip(*a)) for a in block))]
        exact = sum(prod(h[v]-1 for h, v in zip(rows+cols, (*a, *zip(*a)))) for a in block)
        a, b = convolution(rows, total), convolution(cols, total)
        assert exact == 450 and exact**2 <= a*b
        assert a == b == 16087


def check_arrays():
    inv, D, G = pow(2**95, -1, 3**52), 3**52, 3**44
    for i, n, k in [(0, 21, 13), (1, 29, 18)]:
        pin([w[i] for w in SHARED], n, k)
    keys = {}
    for g, triple in enumerate(BUNDLES):
        for mask in range(1, 7):
            keys[g, mask] = tuple((SHARED[mask >> i & 1][0], t) for i, t in enumerate(triple))
    distinct = set(SHARED).union(*keys.values())
    assert len(distinct) == 30
    for u, v in distinct:
        assert u.bit_count() == 13 and v.bit_count() == 18 and v < 2**29
        assert minimum(u, 21) == 21 and minimum(v, 29) == 29

    def pieces(n, k, a):
        return [w for w in range(2**n) if w.bit_count() == k and minimum(w, n) == a]

    early = [x+(y << 4) for x, y in product(pieces(4, 3, 0), pieces(7, 5, 0))]
    rows, cols = pieces(11, 7, 0), pieces(10, 6, 10)
    assert (len(early), len(rows), len(cols)) == (14, 30, 30)
    base = early[0]
    labels = {w: base + (w[0] << 11) + (w[1] << 32) for w in distinct}
    ok = set()
    for r, s in product(rows, cols):
        t = (r << 61) + (s << 72)
        vals = {w: (link(t+x)*inv % D)//G for w, x in labels.items()}
        common = len({vals[w] for w in SHARED}) == 1
        if common:
            assert len(set(vals.values())) == 1
            ok.add((r, s))
    assert len(ok) == 783
    for i in range(2):
        assert min(Counter(x[i] for x in ok).values()) >= 6
    assert all(link(x)*3**44 % G == 0 and minimum(x, 11) == 0 for x in early)
    anchors = [x + labels[SHARED[0]]-base + (r << 61) + (s << 72)
               for x, (r, s) in product(early, ok)]
    assert len(anchors) == 10962 and len({link(x)*inv % D // G for x in anchors}) == 5357
    for x in labels.values():
        assert minimum(x + (rows[0] << 61) + (cols[0] << 72), 82) == 0
    # The whole-link displacement is independent of both early axes and the tail.
    off = {w: (link(x)-link(labels[SHARED[0]]))*3**13 for w, x in labels.items()}
    gaps = {w: x*inv % D for w, x in off.items()}
    assert max(gaps.values()) == gaps[SHARED[-1]] < G
    for u, v, w in keys.values():
        assert 0 < gaps[u] < gaps[v] < gaps[w] < gaps[SHARED[-1]]
    edges = [(a, b) for a, b in permutations(keys, 2)
             if a[0] != b[0] and a[1].bit_count() == b[1].bit_count()]
    assert len(edges) == 216
    for a, b in edges:
        seen = {0}
        for w in SHARED[1:] + keys[a] + keys[b]:
            more = {x+gaps[w] for x in seen}
            assert seen.isdisjoint(more)
            seen.update(more)

    # Use scalar whole-link arrays in cyclic row and column order.
    orders = list(permutations(range(3)))
    arrays, hist = {}, [Counter() for _ in orders]
    for a, b in edges:
        u, v = [tuple(off[w] for w in keys[k]) for k in (a, b)]
        matrix = tuple(tuple(v[2*(i+j)%3]-u[2*(j-i)%3] for j in range(3)) for i in range(3))
        assert {sum(line) for line in (*matrix, *zip(*matrix))} == {sum(v)-sum(u)}
        assert all(matrix[(j-i)%3][(i+j)%3] == v[j]-u[i] for i,j in product(range(3),repeat=2))
        arrays[a, b] = matrix
        for h, order in zip(hist, orders):
            h[tuple(v[j]-u[i] for i, j in enumerate(order))] += 1
    assert len(set(arrays.values())) == 216
    assert len({sum(A[0]) for A in arrays.values()}) == 12
    assert all(sum(x*(x-1) for x in h.values()) == 504 for h in hist)
    # A convolution on lines keeps both margins, allowing unrealized
    # arrays. Count its excess over the common-center energy separately.
    convolution_check(arrays)
    saved = iter(read("collision_arrays"))
    energy = 0
    for a, b in edges:
        matrix = arrays[a, b]
        m = [table[tuple(matrix[(j-i)%3][(i+j)%3] for i, j in enumerate(order))]
             for table, order in zip(hist, orders)]
        assert sorted(m) == [2]*4+[6]*2
        extensions = sum(all(e in arrays for e in combinations((a, b, c, d), 2))
                         for c, d in edges)
        assert extensions == 18
        term = prod(x-1 for x in m)
        assert next(saved) == (*a, *b, 783, 10962, 65772, 5357, 18, 1, *m, term)
        energy += term
    assert next(saved, None) is None and energy == 5400
    print("Verified 216 whole-link arrays, 783 common cells, 972 splits and energy 5400.")


if __name__ == "__main__":
    thresholds()
    mixed()
    check_arrays()
