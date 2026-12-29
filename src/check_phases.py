"""Independent checks for the power-of-three target and arrival calculations."""

import argparse
from collections import defaultdict
import csv
from io import StringIO
from math import log2, log, comb, cos, pi
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]


def advance(n, t):
    count = 0
    for _ in range(t):
        if n & 1:
            count += 1
            n = 3*n+1
        n >>= 1
    return n, count


def check_angles():
    alpha = log2(3)
    assert 1.58496 < alpha < 1.58497
    assert .412 < 2-alpha < alpha-1
    assert 1/16 < 1/(2*7.616) and 1/8 < 1/7.616
    assert .4 + log2(129/128) < .412
    assert 8 < 8+1/81 < 8+4/81 < 129/16
    assert cos(.4*pi/alpha) > .70
    omega = 2*pi/log(3)
    factor = abs((2**(1+1j*omega)-1)/(1+1j*omega))*cos(.4*pi/alpha)
    assert .335884 < factor < .335885
    assert 513**8 < 3*512**8
    assert 400*513 < 401*512 and 128*1007 < 129*1000
    drift = 2*alpha-3
    assert .1699 < drift < .17
    assert (1/20/drift+1/40)*3 < .96
    assert .004-drift/(40*alpha) > .001 and .005+drift/(40*alpha) < .008
    assert .05+.004*alpha > 7*.008 and .05+.005*alpha < .06
    assert 9**40 > 100*8**40
    # Use the exact cylinder rule to check both count shifts in the
    # synchronized ternary step. The key is unchanged for every edge.
    edges = 0
    for h in range(1, 11):
        for x in range(2**h):
            z, w = advance(x, h)
            for r in (0, 1, 2):
                y, v = advance(3*x+r, h)
                lifted_z, lifted_w = advance(x+7*2**h, h)
                lifted_y, lifted_v = advance(3*(x+7*2**h)+r, h)
                assert (v, w) == (lifted_v, lifted_w)
                assert (z == y and w == v+1) == (lifted_z == lifted_y and w == v+1)
                edges += 1
    print(f"Rotation constants and {edges:,} ternary lift comparisons passed")


def check_rotation_grids():
    # Verify the rational approximation and the complete rotated grid
    # at each size with integer powers. No claim to test Rhin's theorem.
    for length in (8, 19, 38, 64, 256, 485, 1024, 2048):
        from fractions import Fraction
        f = Fraction(1/log2(3)).limit_denominator(length)
        a, q = f.numerator, f.denominator
        # Use the Dirichlet numerator when best rational by value differs
        # from the minimizer of distance to an integer.
        if abs(q/log2(3)-a) > 1/length:
            q = min(range(1, length+1),
                    key=lambda i: abs(i/log2(3)-round(i/log2(3))))
            a = round(q/log2(3))
        # The small examples use at most a few million bits.
        mid = 2**(q*length)
        lo = 3**(a*length-1)
        assert lo < mid < 9*lo
        assert sorted((j*a) % q for j in range(q)) == list(range(q))
        for ratio in (1, 3):
            gap = abs(q/log2(3)-a) if ratio == 1 else abs(q/log2(3)-a)*3
            assert gap < ratio/length
    print("Complete rational rotation grids checked at eight lengths")


def check_return_arcs():
    # Verify the particular arcs from (32)-(33) and the telescoping count.
    # For i >= 0 write c_i = ceil(i log_3 2). Then 3^c_i / 2^i has
    # log_3 equal to the rotation phase, including the boundary i=0.
    assert advance(16*(2**44-1)//3, 5) == (2**43, 1)
    assert advance(2**43, 20) == (2**23, 0)
    grids = 0
    for limit in (14, 19, 38, 64, 256, 485, 1024, 2048):
        q = next(j for j in range(1, limit+1)
                 if abs(j/log2(3)-round(j/log2(3))) < 1/limit)
        a = round(q/log2(3))
        assert 3**(a*limit-1) < 2**(q*limit) < 3**(a*limit+1)
        p = (6*pow(a, -1, q)) % q
        r, rem = divmod(p*a, q)
        assert rem == 6 and 0 < p < q
        assert 3**(q*r+5) < 2**(p*q) < 3**(q*r+7)
        # Integer comparisons for membership at every position, with
        # no modular reduction of a floating-point phase.
        height, ceiling = 1, 0
        ceilings, counts = [], [0]
        threshold = 3**r
        for i in range(6*q+p):
            if height < 1 << i:
                height *= 3
                ceiling += 1
            ceilings.append(ceiling)
            counts.append(counts[-1]+(height*threshold < 1 << (i+p)))
        for i in range(6*q):
            assert counts[i+1]-counts[i] == ceilings[i+p]-ceilings[i]-r
            if i <= 5*q:
                assert 1 <= counts[i+q]-counts[i] <= 10
                grids += 1
        for start in (0, 1, q, q+1):
            for length in (1, p, q, 2*q+1, 4*q):
                diff = counts[start+length]-counts[start]+length*r
                tail = sum(ceilings[start+length:start+length+p])
                assert diff == tail-sum(ceilings[start:start+p])
    print(f"Transport example and {grids:,} overlapping return arcs passed")



def direct_lifts(t):
    # Full positive starting representatives and all ternary digit
    # strings, stopped at the first invalid edge. No transfer recurrence.
    counts = [0]*(t+1)
    def visit(x, depth, goal, weight):
        if depth == t:
            return
        for y in range(3*x, 3*x+3):
            z, w = advance(y, t)
            if z == goal and w+depth+1 == weight:
                counts[depth+1] += 1
                visit(y, depth+1, goal, weight)
    for n in range(2**t, 2**(t+1)):
        visit(n, 0, *advance(n, t))
    return counts[1:]


def load_lifts(stream):
    data = defaultdict(list)
    for row in csv.DictReader(stream):
        t, j, count, total = map(int, row.values())
        assert total == 2**t*3**j and j == len(data[t])+1
        assert 0 <= count <= total
        if j > 1:
            assert count <= 3*data[t][-1]
        cutoff = sum(comb(t, k) for k in range(t+1) if 2*k >= t+j)
        assert count <= 2*cutoff*3**j
        data[t].append(count)
    for t, counts in data.items():
        assert len(counts) == t
    return data


def check_lifts(compiled):
    with (ROOT/"data/phase_lifts.csv").open() as handle:
        data = load_lifts(handle)
    assert sorted(data) == list(range(4, 23, 2))
    for t in (4, 6, 8, 10, 12):
        assert data[t] == direct_lifts(t)
    if compiled:
        result = subprocess.check_output([str(ROOT/"build/phase_lifts"),
                                          *map(str, range(1, 13))], text=True)
        small = load_lifts(StringIO(result))
        for t in range(1, 13):
            assert small[t] == direct_lifts(t)
    print("Ternary chain counts, marginal bounds and short exhaustive comparisons passed")


def inverse_choices(x):
    result = []
    for a in range(2, 8):
        odd, r = divmod((x << a)-1, 3)
        if not r and odd % 3:
            result.append((odd, a))
    return result


def check_targets():
    for x in range(1, 10):
        if x % 3:
            assert len(inverse_choices(x)) == 2
            for y, a in inverse_choices(x):
                assert y % 2 and (y > x or y == x == 1) and advance(y, a) == (x, 1)
    # Exhaust the inverse tree at a smaller scale, including its initial padding.
    layer = [(17, 0)]
    for d in range(1, 10):
        layer = [(z, s+a) for x, s in layer for z, a in inverse_choices(x)]
        inputs = {z << (7*d-s) for z, s in layer}
        assert len(inputs) == 2**d
        assert all(advance(x, 7*d) == (17, d) for x in inputs)
    with (ROOT/"data/phase_targets.csv").open() as handle:
        rows = [list(map(int, row.values())) for row in csv.DictReader(handle)]
    t, k = 60000, 1260000
    b = 2**t-5
    # Check the actual trajectory by single shortcuts instead of using its formula.
    x, w = b, 0
    targets = {}
    for i in range(1, 19241):
        x, a = advance(x, 3)
        w += a
        assert w == 2*i
        if i in {row[2] for row in rows}:
            targets[i] = x
    assert x > 40*max(targets.values())
    nearest = round(k/log2(3))
    low = 3**(2*nearest-1)
    assert low < 2**(2*k) < 9*low and k < 2**24
    grid = set()
    for t0, k0, i, s, j, ell, e, d, E, O, ppm, lo, hi in rows:
        assert (t0, k0) == (t, k)
        assert (s, d, E, O) == (3*i, ell-j, e+3*i, 2*i+ell-j)
        assert 7*d <= e and d >= 162
        y = targets[i]
        assert 512*3**j <= 512*y <= 513*3**j
        assert 2**k <= (16*y)**21 and (16*y)**19 <= 2**k
        assert ppm == 10**6*(y-3**j)//3**j
        # All paths have the required counter discrepancy and miss the time window.
        assert 128*3**O <= 128*2**(E-3) < 129*3**O
        assert -30*k <= O*k-nearest*E < 0 and 0 < E < k
        # Certify the whole family by the inverse-word sum, and directly
        # follow three different sample lifts to the common anchor.
        denominator = 8*y*3**d
        assert (10**6+lo)*denominator <= (10**6*(b-1) << e)
        assert (10**6+hi)*denominator >= (10**6*b << e)
        assert 0 < lo < hi and 128*hi < 10**6
        for pattern in (0, 1, 2):
            z, steps = b, 0
            for index in range(d):
                z, a = inverse_choices(z)[index % 2 if pattern == 2 else pattern]
                steps += a
            n = z << (e-steps)
            assert advance(n, e) == (b, d)
            assert 8*y < n and 16*n <= 129*y
        grid.add((i, ell))
    assert grid == {(i, ell) for i in (16325, 16866, 17379, 17920, 18433)
                    for ell in (39994, 40047, 40100)} and len(rows) == 15
    print("All 15 target and offset pairs, 45 individual lifts, and 512 short leaves passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--compiled", action="store_true")
    args = parser.parse_args()
    check_angles()
    check_rotation_grids()
    check_return_arcs()
    check_lifts(args.compiled)
    check_targets()
