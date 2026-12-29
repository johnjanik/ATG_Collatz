"""Independent finite checks for consecutive Collatz resolutions."""
import argparse
import csv
from io import StringIO
import itertools
import math
from pathlib import Path
import tempfile
import subprocess

import resolution_profiles as rp

ROOT = Path(__file__).resolve().parents[1]


def read_scan(stream):
    return [tuple(map(int, row.values())) for row in csv.DictReader(stream)]


def direct(bits):
    # Uncached full orbits, using the ordinary step followed by forced halving.
    # Count grid incidences by testing k, independently of the interval formula.
    stats = {m: [0]*10 for m in range(5, bits+1)}
    for n in range(17, 2**bits+1):
        x = n
        e = w = 0
        while x > 1:
            if x % 2:
                x = 3*x+1
                w += 1
            x //= 2
            e += 1
            assert e <= 4096
            if x < 2 or not 8*x < n <= 16*x <= 2**bits:
                continue
            m = (16*x-1).bit_length()
            v = stats[m]
            v[0] += 1
            for k in range(1, e+1):
                if k <= e < 2*k:
                    assert -30*k <= k*w-e*round(k/rp.ALPHA) < 0
                    v[1] += 1
            for i, threshold in enumerate((10*m, 12*m, 15*m, 19*(m-1)), 2):
                v[i] += e >= threshold
            if e > v[6]:
                v[6:] = [e, n, x, w]
    return [(m, *stats[m]) for m in stats]


def check_scan(compiled):
    with (ROOT/"data/resolution_scan.csv").open() as f:
        rows = read_scan(f)
    assert [r[0] for r in rows] == list(range(5, 29))
    for m, visits, grids, t10, t12, t15, possible, E, n, y, W in rows:
        assert visits >= t10 >= t12 >= t15 >= possible == 0
        assert E < 19*(m-1) and visits <= grids <= E*visits
        assert 8*y < n <= 16*y and 2**(m-1) < 16*y <= 2**m
        x = n
        seen = set()
        w = 0
        for _ in range(E):
            assert x > 1 and x not in seen
            seen.add(x)
            w += x % 2
            x = (x if not x % 2 else 3*x+1)//2
        assert (x, w) == (y, W)
    assert sum(r[1] for r in rows) == 933126742
    assert sum(r[2] for r in rows) == 14823013375
    with (ROOT/"data/resolution_late.csv").open() as f:
        late = read_scan(f)
    assert len(late) == 5 and len(set(late)) == 5
    top_n, top_y, top_e = 63728127, 4589716, 446
    assert (27, top_n, top_y, top_e, 279) in late
    # All omitted arrivals have E/log2(16y) < 17 by construction.
    assert 2**top_e > (16*top_y)**17
    assert (16*top_y)**17068 < 2**(1000*top_e) < (16*top_y)**17069
    for m, n, y, e, w in late:
        assert (16*y-1).bit_length() == m and 8*y < n <= 16*y
        assert e >= 17*(m-1)
        x, odd = n, 0
        for _ in range(e):
            assert x > 1
            if x % 2:
                odd += 1
                x = 3*x+1
            x //= 2
        assert (x, odd) == (y, w)
        assert (16*top_y)**e <= (16*y)**top_e
        for k in range(e//2+1, e+1):
            rounded = round(k/rp.ALPHA)
            assert 3**(2*rounded-1) < 2**(2*k) < 3**(2*rounded+1)
            assert -30*k <= w*k-rounded*e < 0
    baseline = direct(16)
    assert rows[:len(baseline)] == baseline
    if compiled:
        for bits, cache in ((5, 1), (12, 12), (16, 4), (16, 10), (19, 17)):
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp)/"late.csv"
                raw = subprocess.check_output([str(ROOT/"build/resolution_scan"),
                                               str(bits), str(cache), str(path)], text=True)
                assert read_scan(StringIO(raw)) == rows[:bits-4]
                with path.open() as f:
                    assert read_scan(f) == [v for v in late if v[0] <= bits]
    print(f"Checked {len(rows)} latest visits and uncached inputs through 2^16")


def check_windows():
    tests = 0
    # Use integer centers A and integer D, so every endpoint is exact.
    for A in (34, 49, 73, 91, 120, 137):
        for D in (1, 2, 4):
            for e in range(15, 180):
                lo = max(32, 37, e//2+1, ((e-A)**2+D*D-1)//(D*D))
                hi = min(63, 59, e)
                brute = [k for k in range(32, 64) if 37 <= k <= 59
                         and k <= e < 2*k and abs(e-A)**2 <= D*D*k]
                assert brute == list(range(lo, hi+1))
                tests += 1
    print(f"Checked {tests:,} exact resolution intervals")


def check_greedy():
    tests = losses = 0
    # Every consecutive sublist, including those that split a tie in j.
    for values in itertools.combinations_with_replacement(range(7), 6):
        for gap in (1, 2, 3, 4):
            chosen = []
            for i, v in enumerate(values):
                if not chosen or v-values[chosen[-1]] >= gap:
                    chosen.append(i)
            for i in range(len(values)):
                # Maximal size of a separated subset of [i,j] by DP.
                dp = []
                for j in range(i, len(values)):
                    prior = max((dp[t-i] for t in range(i, j)
                                 if values[j]-values[t] >= gap), default=0)
                    dp.append(1+prior)
                    optimum = max(dp)
                    loss = optimum-sum(i <= z <= j for z in chosen)
                    assert loss in (0, 1)
                    if i == 0 and j == len(values)-1:
                        assert loss == 0
                    losses += loss
                    tests += 1
    assert 0 < losses < tests
    print(f"Checked {tests:,} separated sublists, including {losses:,} one-target losses")


def integral(lo, hi, steps=2048):
    # Simpson integration of the standard normal density, independent of erfc.
    dx = (hi-lo)/steps
    def val(i):
        return math.exp(-0.5*(lo+i*dx)**2)
    total = val(0)+val(steps)
    total += sum((4 if i % 2 else 2)*val(i) for i in range(1, steps))
    return dx*total/(3*math.sqrt(2*math.pi))


def check_profiles():
    sigma = math.sqrt(2*math.log(3)**2*math.log(2)/math.log(4/3)**3)
    assert abs(sigma-rp.SIGMA) < 1e-12
    beta = rp.C*rp.ALPHA/2
    assert abs(beta-rp.BETA) < 1e-12
    with (ROOT/"data/resolution_profiles.csv").open() as f:
        data = [tuple(map(float, row.values())) for row in csv.DictReader(f)]
    assert [d[0] for d in data] == list(rp.WIDTHS)
    for D, plain, minimum, loss, r90, r99 in data:
        assert plain > minimum > 0 and 0 < r99 < r90
        for bias, value in ((0, plain), (beta, minimum),
                            (beta+r90, .9*minimum), (beta+r99, .99*minimum)):
            a = D*math.sqrt(20)
            p = integral((-a-bias)/sigma, (a-bias)/sigma)
            assert abs(p-value) < 1e-10
        step = 1e-4
        num = (rp.mass(D, 0)-rp.mass(D, step))/step
        assert abs(num-loss) < 4e-7
        for x in (-8, -1, 0, 3, 14):
            vals = []
            for i in range(-32, 33):
                shift = beta*i/32
                vals.append(rp.cdf((x+a-shift)/sigma)-rp.cdf((x-a-shift)/sigma))
            assert abs(min(vals)-rp.mass(D, x)) < 1e-12
    print(f"Checked {len(data)} pairs of clock profiles, slopes and inverse radii")


def check_cuts():
    with (ROOT/"data/resolution_cuts.csv").open() as f:
        rows = read_scan(f)
    assert [r[0] for r in rows] == list(range(2, 19))
    total = 0
    alpha = math.log2(3)
    threshold = 1.02/alpha
    kappa = 1.003+threshold*math.log2(threshold)+(1-threshold)*math.log2(1-threshold)
    assert .063301 < kappa < .063302
    for H, union, marginal, bound, size in rows:
        assert size == 6**H and 0 <= union <= marginal <= bound
        assert bound/size <= 2**(1-kappa*H)/(1-2**(-.01))
        if H > 7:
            continue
        # Actual inverse shortcut trees at high positive representatives.
        # Enumerate every residue of the full joint modulus independently.
        past = []
        for residue in range(3**H):
            x = residue+6**H
            parents = [(x, 0)]
            layers = [[]]
            for h in range(1, H):
                parents = ([(2*u, w) for u, w in parents] +
                           [((2*u-1)//3, w+1) for u, w in parents if u % 3 == 2])
                layers.append([w for u, w in parents
                               if alpha*w-h >= .01*h+.003*H])
            past.append(layers)
        future = []
        for residue in range(2**H):
            x, w = residue+6**H, 0
            weights = [0]
            for l in range(1, H):
                w += x % 2
                x = (x if x % 2 == 0 else 3*x+1)//2
                weights.append(w)
            future.append(weights)
        u = d = b = 0
        for y in range(size):
            layers, weights = past[y % 3**H], future[y % 2**H]
            good = 0
            for h in range(1, H):
                l = H-h
                v = weights[l]
                if alpha*v-l < .01*l+.003*H:
                    continue
                ways = sum(alpha*(w+v) >= 1.02*H-.4 for w in layers[h])
                b += ways
                good += ways > 0
            u += good > 0
            d += good
        assert (u, d, b) == (union, marginal, bound)
        total += size
    print(f"Verified all three mixed-residue counts on {total:,} joint classes")


def check_segments():
    # Enumerate a complete aligned period far above the possible rounding
    # correction. Raise both sides of the true gain test to the 50th power.
    checked = 0
    for H in range(1, 15):
        counts = [0]*(H+1)
        allowed = [3**(50*a) >= 2**(51*H) for a in range(H+1)]
        hits = 0
        for n in range(2**64, 2**64+2**H):
            y, w = n, 0
            for _ in range(H):
                w += y % 2
                y = (y if y % 2 == 0 else 3*y+1)//2
            gain = y**50 >= n**50 * 2**H
            assert gain == allowed[w]
            hits += gain
            counts[w] += 1
            checked += 1
        assert counts == [math.comb(H, a) for a in range(H+1)]
        assert hits == sum(math.comb(H, a) for a in range(H+1) if allowed[a])
    print(f"Checked actual gain and common-start odd weights on {checked:,} segments")


def check_rate():
    # Minimize the entropy cost without using its derivative, then check
    # the stationary equation and the change of measure separately.
    lg = math.log2
    alpha = lg(3)
    rho, gamma, theta = 1.01/alpha, .003/alpha, .007/alpha

    def entropy(x):
        return -x*lg(x)-(1-x)*lg(1-x)

    def cost(t):
        return (1.003+.01*t-t*entropy(rho+gamma/t)
                -(1-t)*entropy(rho+theta/(1-t)))

    lo, hi = gamma/(1-rho), .3
    for _ in range(44):
        left, right = (2*lo+hi)/3, (lo+2*hi)/3
        if cost(left) < cost(right):
            hi = right
        else:
            lo = left
    assert abs((lo+hi)/2-.0342073015) < 2e-7

    def divergence(x):
        return rho*lg(rho/x)+(1-rho)*lg((1-rho)/(1-x))

    lo, hi = gamma/(1-rho), .3
    for _ in range(54):
        t = (lo+hi)/2
        r, s = rho+gamma/t, rho+theta/(1-t)
        if divergence(r)-divergence(s) > .01:
            lo = t
        else:
            hi = t
    rate = cost(t)
    assert .06391736936 < rate < .06391736938
    assert .03420730149 < t < .03420730150
    assert .69257195 < r < .69257196 and .64181198 < s < .64181199
    coef2 = lg(s/(1-s))
    coef1 = alpha+lg(r/(1-r))-coef2
    assert coef1 > coef2 > 0
    checked = 0
    for H in range(2, 25):
        for u in range(1, H):
            l = H-u
            for a in range(u+1):
                past = math.comb(u, a)*r**a*(1-r)**(u-a)
                i = a-rho*u-gamma*H
                for b in range(l+1):
                    future = math.comb(l, b)*s**b*(1-s)**(l-b)
                    excess = a+b-H*1.02/alpha
                    value = math.comb(u, a)*math.comb(l, b)/(3**a*2**l)
                    model = past*future*2**(-rate*H-coef1*i-coef2*excess)
                    assert abs(value/model-1) < 1e-12
                    checked += 1
    print(f"Verified the entropy rate {rate:.12f} and {checked:,} weight identities")



def check_height():
    # The constants in the three alternatives, with their safety margins.
    def entropy(x):
        return -x*math.log2(x)-(1-x)*math.log2(1-x)

    lo, hi = (1/(t-rp.C) for t in (40, 20))
    omega = .0635
    rate_f = 1-entropy(1.0634/rp.ALPHA)
    rate_b = 1-entropy(1.028/rp.ALPHA)/1.028
    assert .0860273461 < rate_f < .0860273462
    assert .09015964 < rate_b < .09015965
    assert rate_f < .035*2.5 < rate_b
    ratio = (1+3**1.5)*2**(-2.5*(1+omega))
    assert .98120237 < ratio < .98120238
    assert 1-omega/hi > .0359964
    assert lo > .02842 and omega-lo > .03
    assert (1+lo)/1.028 > 1+4e-6
    assert omega-1e-5 > .0634 and 1-omega/hi-1e-5 > .035

    # Directly count the prescribed odd prefix and total weight. The
    # identity uses only full periods, independently of the phase net.
    count = trials = 0
    for L in range(10, 18):
        threshold = next(a for a in range(L+1) if 3**(5000*a) >= 2**(5317*L))
        for H in (1, 2):
            found = 0
            goal = threshold+3*H
            for x in range(2**L, 2**(L+1)):
                trials += 1
                u, odd, prefix = x, 0, True
                for i in range(L):
                    if i < H and u % 2 == 0:
                        prefix = False
                        break
                    odd += u % 2
                    u = (u if u % 2 == 0 else 3*u+1)//2
                found += prefix and odd == goal
            assert found == math.comb(L-H, goal-H)
            count += found
    assert count > 0
    print(f"Checked three full-height rates and {count:,} prescribed words on {trials:,} inputs")



if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--compiled", action="store_true")
    opts = parser.parse_args()
    check_windows()
    check_greedy()
    check_profiles()
    check_cuts()
    check_rate()
    check_segments()
    check_height()
    check_scan(opts.compiled)
