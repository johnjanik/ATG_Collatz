"""Rational bounds and independent whole-word checks for simultaneous recurrence."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, prod

from check_collision_energy import link, minimum, rates
from check_increments import read
from check_shared import DL, DU, PL, PU, entropy, logs
from recurrence import ANCHOR, LAYERS, PRIVATE, SHARED


CUTOFF = (
    (None, 1063, 49009, 99573),
    (3695, 51621, 99573, 149618),
    (54253, 102179, 149642, 199662),
    (104811, 152271, 199679, 249707),
    (154904, 202309, 249717, 299751),
    (204942, 252347, 299755, 349795),
)


def moments():
    rate = rates()
    assert PL * logs(3)[1] < 1 < PU * logs(3)[0]
    assert DL < entropy(PU, 1) and entropy(PL, 0) < DU
    scale, b, ell = 10**6, F("125.15"), F("40.77")
    tlo, thi = 1-DU, 1-DL
    jl, jh = scale*tlo, scale*thi
    nsets = 0
    for u, r in product(range(6), range(4)):
        n, k = u+r, 3-r
        if n == 0:
            continue
        nsets += comb(5, u)*comb(3, r)
        eta = u*b + (0, F("57.4705"), F("57.4705"), F("57.4705")+ell)[r]
        # Numerator and denominator of the projected bound are affine
        # in theta if J/M is treated as an independent parameter.
        for j, theta, a in product((jl, jh), (tlo, thi), (0, 520)):
            h0 = j+a
            plain = n*h0 - (j+3*a+4) + ell - 552
            corr = max(0, k-1)*a + rate.get(k, 0)
            projected = (plain + theta*((k-n)*h0 - corr + 1276-eta))/(1-theta)
            assert max(plain, projected) > CUTOFF[u][r]+F(".001"), (u, r)
    assert nsets == 255 and 7*DL > 6
    for r, gaps, anchors in ((1, 543, 1005), (2, 47969, 48951), (3, 98013, 99390)):
        assert CUTOFF[0][r]-520*r == gaps
        assert CUTOFF[0][r]-F("57.4705")-(b if r == 3 else 0) > anchors
    # q=3 uses the archived ninth moment at its own tilt.
    from check_cross_histories import bounds, cost
    final = bounds(read("cross_moments"))
    eta9 = F("1.000332944332")
    assert final[9] < (eta9-1)*eta9**201
    assert scale*(logs(eta9)[1]+18*cost(F(".63038"))) < F("497.11")
    rate.update({1: 0, 9: F("497.11")})
    caps = ((144507, 144547, 144560), (94512, 94539, 94548), (44517, 44532, 44543))
    for rank, q in product(range(3), (1, 2, 3)):
        c = (3*rate[q], rate[2*q]+rate[q], rate[3*q])[rank]
        for j, theta, a in product((jl, jh), (tlo, thi), (0, 520)):
            k = (3-rank)*j+3*a+2*rank+552-(F("83.27")-F("21.25")*rank)
            k += theta*(((3*q+rank-3)*a+c)/q-3*(j+a)-1276)
            assert k < caps[rank][q-1], (rank, q)
    assert DL*46863 > 44517
    assert jl+4-F(3, 2)*(44543-40000*DL) > 40230
    assert 6*b-724 == F("26.90")
    assert 6*b+F("14.9705")+F("42.50")-724 == F("84.3705")
    # The comparison model has b bits in its matching label and
    # log population 8J - 1276 M + 7b. No failing degree is expensive.
    for u, r in product(range(6), range(4)):
        if u+r:
            assert (u+r)*jl-1276+6*b-CUTOFF[u][r] > F("40000.001")
    assert 1276-6*b > 524 and 1276-7*b > 399
    # With 2^(40000 M) steps, every matching can still repeat
    # exponentially often above its floor, even for the 3-cycles.
    spread = 40000
    assert jl > b+spread
    assert 8*jl-1276-b > jh+2*spread
    for cycles in (1, 2, 3):
        minimum = max(0, b-552+(cycles-1)*(jh-2))
        assert cycles*jl-1276+6*b-spread-minimum > 9000
    assert (1-tlo)*(spread+b)+thi*(3*jh+1276) < jl
    assert 3*thi*(3*jh+1276) < jl
    assert 39900-spread+F("84.3705")-F("40.77") < 0
    print("Checked all 255 deletion thresholds and nine population moment bounds.")


def distances():
    scales = [(".0000019", F(".09")), (".00000668", F(".33")),
              (".00329", 169), (".00495", 254), (".00156", 80),
              (".00165", F("84.68")), (".05", 2702),
              (".1", 5717), (".25", 17316), (".483", 50208), (".484", 50422)]
    for t, lower in scales:
        v = F(t)
        # d >= DL and the agreement bias is above 1/2, so its
        # entropy is largest at the lower endpoint for p.
        u = (PL-v/2)/(1-v)
        assert u > F(1, 2)
        assert 10**6*(DL-v-(1-v)*entropy(u, 0)) > lower
    assert 10**6*entropy(F(".0000019"), 0) < F("38.86")
    assert 10**6*entropy(F(".00000668"), 0) < F("124.48")
    assert F("125.15")-F("40.77")+2*F("84.3705") < 254
    for j, bound in enumerate((293, 189, 44)):
        b = F("125.15")
        ell = (2-j)*b if j < 2 else F("40.77")
        upper = 6*b+F("14.9705")+F("21.25")*j+2*min((2-j)*b, ell)-724-ell
        assert upper < bound
    # Test a genuinely adaptive law on all input and difference paths.
    # The strategy sees lower bits only. Count before any weight restrictions.
    for n in range(1, 8):
        def par(x):
            y = 0
            for i in range(n):
                if x & 1:
                    y += 1 << i
                    x = 3*x+1
                x //= 2
            return y

        size = 1 << n
        words = list(map(par, range(size)))
        assert sorted(words) == list(range(size))
        mass = Counter()
        for x, z in product(range(size), repeat=2):
            a, b = words[x], words[(x+z) % size]
            num = 1
            for i in range(n):
                v = 1 + ((x % (1 << i)) + 2*(z % (1 << i)) + i) % 3
                num *= v if z >> i & 1 else 4-v
            diff, ones = (a ^ b).bit_count(), (a & b).bit_count()
            mass[diff, ones] += num
        for bias in (F(1, 2), F(2, 3), F(7, 10)):
            assert sum(s*bias**k*(1-bias)**(n-r-k)/2**r
                       for (r, k), s in mass.items()) == 4**n
    print("Verified the causal count on every path through seven bits and the distance cutoffs.")


def pin():
    # The right endpoint is the first minimum iff every nonempty
    # remaining suffix has negative height increment.
    def valid(i, w, c, n):
        if 3**w > 2**(n-i):
            return
        if i == n:
            yield c
            return
        if w:
            yield from valid(i+1, w-1, 3*c+2**i, n)
        if n-i > w:
            yield from valid(i+1, w, c, n)

    for part, n, k, expected in [(0, 21, 13, [13, 5, 4, 1, 1]),
                                 (1, 29, 18, [24868, 343, 48, 2, 1])]:
        allowed = set(valid(0, k, 0, n))
        first = link(ANCHOR[part])
        pool = allowed
        for choices, count in zip(SHARED, expected):
            offsets = {link(w[part])-first for w in choices}
            pool = {v for v in pool if any(v+t in allowed for t in offsets)}
            assert len(pool) == count
        assert pool == {first}


def finite():
    pin()
    d, g, inv = 3**52, 3**44, pow(2**95, -1, 3**52)

    def choices(n, k, a):
        return [v for v in range(2**n) if v.bit_count() == k and minimum(v, n) == a]

    early = [a+(b << 4) for a, b in product(choices(4, 3, 0), choices(7, 5, 0))]
    rs, cs = choices(11, 7, 0), choices(10, 6, 10)
    assert len(early) == 14 and len(rs) == len(cs) == 30
    labels = {ANCHOR, *(x for u in SHARED for x in u),
              *((x, y) for x in LAYERS for p in PRIVATE for y in p)}
    assert len(labels) == 95
    assert [link(x)-link(LAYERS[0]) for x in LAYERS] == [0, 463056, 379612, 842668]
    base = {w: early[0]+(w[0] << 11)+(w[1] << 32) for w in labels}
    for (x, y), word in base.items():
        assert x.bit_count() == 13 and minimum(x, 21) == 21
        assert y.bit_count() == 18 and minimum(y, 29) == 29
        assert minimum(word+(rs[0] << 61)+(cs[0] << 72), 82) == 0
    assert all(link(x)*3**44 % g == 0 and minimum(x, 11) == 0 for x in early)
    ok = set()
    for r, s in product(rs, cs):
        end = (r << 61)+(s << 72)
        bins = {w: link(x+end)*inv % d // g for w, x in base.items()}
        if len(set(bins.values())) == 1:
            ok.add((r, s))
        else:
            assert all(bins[w] != bins[ANCHOR] for w in SHARED[3])
    assert len(ok) == 585
    for j in range(2):
        assert min(Counter(t[j] for t in ok).values()) >= 6
    used = {link(base[ANCHOR]-early[0]+x+(r << 61)+(s << 72))*inv % d // g
            for x, (r, s) in product(early, ok)}
    assert len(used) == 4723
    whole = {w: (link(t)-link(base[ANCHOR]))*3**13 for w, t in base.items()}
    gap = {w: h*inv % d for w, h in whole.items()}
    assert len(set(gap.values())) == 95 and max(gap.values()) < g
    # Possible signed sums of the five shared gaps, including omissions.
    shared = {0}
    for u in SHARED:
        shared = {s+t for s in shared for t in (0, gap[u[0]], -gap[u[0]], gap[u[1]], -gap[u[1]])}
    assert len(shared) == 5**5
    forms = {tuple(x+y for x, y in zip(z[:3], z[3:])) + (sum(z[3:]),)
             for z in product((-1, 0, 1), repeat=6)}
    forms.remove((0, 0, 0, 0))
    hist = [Counter() for _ in range(6)]
    full = Counter()
    cases = []
    for digits in product(*PRIVATE):
        for i, j in permutations(range(4), 2):
            left = [(LAYERS[i], y) for y in digits]
            right = [(LAYERS[j], y) for y in digits]
            x, y, z = [gap[w] for w in left]
            assert 0 < x < y < z
            step = gap[right[0]]-x
            assert all(gap[b]-gap[a] == step for a, b in zip(left, right))
            if i < j:
                assert not any(a*x+b*y+c*z+f*step in shared for a, b, c, f in forms)
            if (i ^ j) == 3:
                continue
            lines = tuple(tuple(whole[right[q]]-whole[left[p]] for p, q in enumerate(order))
                          for order in permutations(range(3)))
            for h, line in zip(hist, lines):
                h[line] += 1
            full[lines] += 1
            unit = 2**11 * 3**31
            assert lines[0][0] % unit == 0
            cases.append((lines, lines[0][0] // unit, step, (LAYERS[i]^LAYERS[j]).bit_count()))
    stats = Counter()
    for lines, shift, r, distance in cases:
        m = tuple(h[line] for h, line in zip(hist, lines))
        assert m == (686, 14, 14, 2, 2, 14) and full[lines] == 2
        stats[shift, r, distance, m] += 1
    saved = iter(read("recurrence"))
    total = energy = 0
    for mask in range(32):
        for (shift, r, distance, m), n in sorted(stats.items()):
            term = n*prod(x-1 for x in m)
            expected = (mask, shift, r, distance, 585, 8190, 4723, 49140, n, 7, 2, *m, 2, term)
            assert next(saved) == expected
            total += n
            energy += term
    assert next(saved, None) is None
    assert (total, total*49140, energy) == (87808, 4314885120, 132146210560)
    print("Verified 95 literal labels, 585 cells, 87,808 pairs and energy", energy)


if __name__ == "__main__":
    moments()
    distances()
    finite()
