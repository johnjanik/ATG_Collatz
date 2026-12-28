"""Verify the new direct seed arithmetic, recurrence and uniform ATG price."""
import csv
import sys
from fractions import Fraction as F
from math import ceil, comb, isqrt

from check_cross_histories import cost
from check_increments import read
from check_shared import DL, PL, PU, SIG, entropy, kl, logs
from occupancy_seed import TILT, generate, weights

S = 2**17
GRID = 2**40


def check_ranges():
    # The two primality and root-order checks validate the NTT moduli.
    for p, g, factors in [(2013265921, 31, (2, 3, 5)), (3221225473, 5, (2, 3))]:
        assert all(p % j for j in range(2, isqrt(p)+1))
        assert (p-1) % 2**26 == 0
        assert all(pow(g, (p-1)//j, p) != 1 for j in factors)
    for r in range(5, 27):
        f = weights(r)
        assert max(f) < 2013265921
        norm = sum(comb(r, i)*w*w for i, w in enumerate(f))
        assert norm < 2013265921*3221225473
        assert 2*norm+2**r*(2*S+1) < 2**64
        assert 2*3**r < 2**64  # x+1 increases by at most a factor of 3/2


def naive(r):
    """Quadratic correlation with explicit fixed-point rounding."""
    n = 1 << r
    weights_by_k = weights(r)
    f = []
    for i in range(n):
        x, k = i, 0
        for _ in range(r):
            if x & 1:
                k += 1
                x = 3*x+1
            x //= 2
        f.append(weights_by_k[k])
    c = [sum(f[i]*f[(i+z) % n] for i in range(n)) for z in range(n)]

    def power(x, up):
        v = GRID
        for _ in range(18):
            v = (v*x + (GRID-1 if up else 0))//GRID
        return v

    def convert(x):
        return ceil(F(x*GRID, 2*n*S*S))

    for j in range(r):
        ids = [z for z in range(n//2) if (z & -z) == (1 << j if j < r-1 else 0)]
        a = sorted(convert(c[z]+c[z+n//2]) for z in ids)
        b = sorted(convert(abs(c[z]-c[z+n//2])+n*(2*S+1)) for z in ids)
        v = sum(power(x+y, True)+power(abs(x-y), True)-2*power(x, False)
                for x, y in zip(a, b))
        yield r, j, v


def recurrence():
    seed = list(read("occupancy_seed"))
    assert [(r, v) for r, v, _ in seed] == [(26, i) for i in range(26)]
    assert all(u > 0 for r, v, u in seed)
    b = F(sum(u for r, v, u in seed), 2**26*GRID)
    assert F(".16670257484") < b < F(".16670257485")
    ratio = (2*(TILT**2 + (1-TILT)**2))**18 / 2
    prev = 26
    stream = iter(read("form_rank"))
    for j in range(26, 258, 7):
        groups = []
        for i in range(8):
            row = next(stream)
            assert row[:-1] == (18, 59805, 20, 257, 7, 32, 26, j, i)
            groups.append(F(row[-1], 2**(j+42*18)))
        if j == 26:
            old = F(sum(v for _, v in read("rectangle_seed")), 2**(19+54*18))
            assert F(".1678226598") < sum(groups[:7])+min(groups[-1], ratio**7*old)
            continue
        assert j == prev+7
        b = sum(groups[:7])+min(groups[7], ratio**7*b)
        b = F(ceil(b*2**96), 2**96)
        prev = j
        if j == 124:
            assert b < F(".045242988")
        if j == 236:
            assert b < F(".013103601")
    assert next(stream, None) is None
    eta = F("1.00400943346")
    exponent = F(".0057728247")
    assert b < F(".01116755529") and b < (eta-1)*eta**256
    assert logs(eta)[1] < exponent
    return exponent


def price(exponent):
    # Cross-histories, Theorem 7. Only the correlation pressure changes.
    a, c = F(".632267"), F(".61572")
    beta, saving, grid = F(".000891061"), F(".00001099"), F(".000000974")
    al, au = logs(3)
    d = entropy(PL, 0)
    e = exponent + 36*cost(TILT)
    assert e < F(".123709")
    assert (F(17, 2)-e)*al > 12
    assert (DL-1)*au/3-saving/4-logs(a/(1-a))[1]+logs(c/(1-c))[0] > F("-.14")
    assert logs(SIG/(1-SIG))[1]-logs(a/(1-a))[0] < 1
    assert 14*(-96*F(".14")-F(4, 3))+64*12 > 0
    diff = logs(a/(1-a))[0]-logs(c/(1-c))[1]
    slope = d+cost(c)-1+grid/4
    assert slope < 0 < diff
    u = (d+cost(a)+(beta-saving*(SIG-PU))/4
         + al*SIG/3*slope-diff*(SIG-PU))
    w = au*SIG/3+96*u-(beta-saving*(SIG-PL)+4*kl(SIG, a, 0))/3
    v = 1+18*(2*d-1)+e+(F(17, 2)*(1+F(".000459283"))-e
                          + 36*cost(F(".6309297")))*(au*SIG-1)
    upper = F(3, 2)*(14*w+64*v)/78
    print("Uniform price upper coefficient", float(upper))
    assert upper < F("45.60957593") < F("45.609576")


if __name__ == "__main__":
    check_ranges()
    if "--compiled" in sys.argv:
        for r in (5, 6, 9, 10, 11):
            raw = csv.reader(generate(r).splitlines())
            assert next(raw) == ["depth", "valuation", "numerator"]
            assert [tuple(map(int, row)) for row in raw] == list(naive(r))
        print("Checked the binary seed against direct quadratic sums at five depths.")
    price(recurrence())
