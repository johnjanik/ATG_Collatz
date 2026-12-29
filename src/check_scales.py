"""Check interval endpoints by integration, the closed band by forward replay,
and the branch scan by independent scalar iteration and two low-bit splits."""

import csv
import itertools
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path

from scales import DENS, DEPTHS, HIGH, LOW, UNIT, Y, Node, analyze

ROOT = Path(__file__).resolve().parents[1]


def read(name):
    with (ROOT/"data"/(name+".csv")).open() as source:
        return list(csv.DictReader(source))


def prefix_test(depth):
    return (3**depth).bit_length()-1


def verify_bounds():
    from check_suffix import parameters

    parameters()
    for d in range(513):
        assert prefix_test(d) == 1584962*d//1000000
    for m, den in itertools.product(DEPTHS, DENS):
        for d in range(m, m+m//den):
            assert (14870109*den-10**7)*d//(10**7*den) == (14870119*den-10**7)*d//(10**7*den)
            assert (15411555*den+10**7)*d//(10**7*den) == (15411567*den+10**7)*d//(10**7*den)


def paths(x, max_depth=512):
    """Full odd states, powers of two and reciprocal maximum for each survivor."""
    z, twos, powers, invmax = x, 1, 1, 0
    for d in range(1, max_depth+1):
        z = 3*z+1
        t = z & -z
        twos *= t
        z //= t
        powers *= 3
        if powers < twos:
            return
        if twos > 3*invmax:
            target, delay = z, d
        invmax = max(3*invmax, twos)
        if d >= 150:
            yield d, z, twos, powers, invmax, target, delay
    raise ValueError("raise depth limit")


def replay():
    tables = {(m, den): {} for m in DEPTHS for den in DENS}
    for row in read("average_origins"):
        x = int(row["origin"])
        if x >= 6*Y:
            continue
        path = list(paths(x))
        assert path
        for m in DEPTHS:
            if path[-1][0] < m:
                break
            for den in DENS:
                if path[-1][0] < m+m//den-1:
                    continue
                left, right = [], []
                for d, z, twos, power, inv, y, j in path[m-150:m-150+m//den]:
                    s = twos.bit_length()-1
                    if not (14870119*den-10**7)*d <= s*10**7*den <= (15411555*den+10**7)*d:
                        break
                    assert z < power
                    left.append(F(z*twos, power))
                    right.append(F(z*twos, inv))
                else:
                    if left[0] < 6*Y:
                        tables[m, den][x] = Node(x, j, y, tuple(left), tuple(right))
    return tables


def length_check(bands, low, high):
    # An independent sweep by starts and stops, flooring only after the
    # outer ends of each connected piece have been found.
    points = sorted((h, step) for a, b in bands for h, step in [(a,-1), (b,1)])
    active = total = rounding = 0
    for h, step in points:
        if not active:
            start = h
        active -= step
        if not active:
            amount = (h-start)*F(2*UNIT, 3)
            total += int(amount)
            rounding += amount.denominator > 1
    assert (total, total+rounding) == (low, high)


def windows():
    checked = 0
    expected = {(int(t["M"]), int(t["tolerance_den"])): {k:int(v) for k,v in t.items()}
                for t in read("scale_lengths")}
    assert len(expected) == 18

    def inspect(v, nodes, later, m, threshold, lo, hi, cut):
        nonlocal checked
        checked += 1
        z = v.x
        direct = []
        for _ in range(m):
            z = 3*z+1
            while not z & 1:
                z >>= 1
            if z in nodes:
                direct.append(nodes[z])
        assert later == direct
        # At hi take the continuous limit from the left.
        h = F(cut)
        covered = 0
        for offset in [v]+direct:
            for b, c in zip(offset.left, offset.right):
                covered += max(0, 2*h/max(b, h)-2*h/min(c, 2*h))
        loss = 1-covered/len(v.left)
        if cut == lo:
            assert loss >= threshold
        elif cut == hi:
            assert loss <= threshold
        else:
            assert loss == threshold
        if cut > lo:
            pieces.append((lo, cut))

    for key, nodes in replay().items():
        pieces = []
        observed = analyze(*key, nodes, inspect=inspect)
        assert observed == expected[key]
        length_check(pieces, observed["bad_lower"], observed["bad_upper"])
        m, _ = key
        # Assign components by walking the functional graph from each node.
        starts = {}
        for v in nodes.values():
            u = v
            while u.target in nodes:
                w = nodes[u.target]
                assert w.x > u.x and all(b > c for b,c in zip(w.left,u.right))
                u = w
            starts[u] = min(starts.get(u, v.left[-1]), v.left[-1])
        forest = []
        for end, left in starts.items():
            cap = len(end.right)/sum(1/c for c in end.right)
            a, b = max(LOW, left), min(HIGH, cap*(1+F(1, 2**(m//25)))/2)
            if a < b:
                forest.append((a, b))
        length_check(forest, observed["forest_lower"], observed["forest_upper"])
    print(f"Checked {checked:,} thresholds by direct integration and all 18 unions by endpoint sweep.")


def band_cover():
    m, k, R, n = 2100, 2090, 3135, 4
    base = 1 << (R-2)
    end = 150*base
    for row in read("scale_cover"):
        x = int(row["x_hex"], 16)
        assert x % 2 and x < 1 << R and 101*x <= end < 112*x
        end = 112*x
        # Replay the supplied integers directly. Check the complete string
        # of small gains, every marked endpoint and the whole h interval.
        z, s, power = x, 0, 1
        small = []
        tail = {}
        events = []
        for t in range(m+n+100):
            if 8**7 * power <= 9**7 << s:
                small.append((t, s))
            if s >= R and s < R+61:
                events.append(t)
            if m <= t < m+n+12:
                tail[t] = z, s, power
            z = 3*z+1
            while not z & 1:
                z >>= 1
                s += 1
            power *= 3
        assert events == list(range(k, k+int(row["extra_odds"])))
        assert [t for t,s in small] == [0,1,2,3,4,5,6,7,8,10,12,14]
        assert all(s == 3*(t//2)+t%2 for t,s in small)
        low = min(tail[t][0] for t in range(m, m+n+11))
        assert low.bit_length() == int(row["min_terminal_bits"]) and low > 8*2**84
        for d in range(m, m+n):
            for i in range(0, 13, 2):
                z, s, p = tail[d+i]
                assert 1488*d <= 1000*(s-3*i//2) <= 1541*d
                assert z < 3**d and x*p < z << s
                if not i:
                    assert 100*z << s < 101*x*p
                    assert 100*9*z << s > 112*x*8*p
                elif i == 12:
                    assert 100*9**7*z << s > 224*x*8**7*p
    assert end >= 300*base
    print("Eight genuine starts cover the closed band [2^3133,2^3134] at depth 2100.")


def small_fourier():
    # Compare a product of observed characters with direct enumeration.
    from cmath import exp, pi
    from precision import TILES, lift
    for m in range(1, 7):
        width = 3+3*m+4
        for freq in (1, 2, 9, 16):
            def character(tiles):
                bits = TILES[0]+sum((TILES[j] for j in tiles), ())+4*(1,)
                x = lift(bits)[0]
                return exp(2j*pi*freq*x/(1 << width))
            base = character([0]*m)
            got = base
            for j in range(m):
                got *= sum(character([0]*j+[u]+[0]*(m-1-j))/base for u in range(3))/3
            actual = sum(map(character, itertools.product(range(3), repeat=m)))/3**m
            assert abs(actual-got) < 1.e-10
    print("Checked 24 Fourier products with suffix bits fixed, by full enumeration.")


def small_scan():
    exe = str(ROOT/"build"/"scale_scan")
    for sign in (1, -1):
        for cap, depth, split in [(20000, 30, 13), (50000, 65, 16), (123457, 87, 14)]:
            rows = subprocess.check_output([exe, str(cap), str(depth), str(split), str(sign)], text=True)
            found = list(map(int, rows.splitlines()[1:]))
            exact = []
            for x in range(1, cap+1, 2):
                z, mult = x, 1
                for t in range(1, depth+1):
                    z = 3*z+sign
                    while not z & 1:
                        z >>= 1
                        mult *= 2
                    if mult > 3**t:
                        break
                else:
                    exact.append(x)
            assert found == exact
    print("Six compiled prefix scans agree with literal forward iteration.")


def spectral():
    from math import cos, pi, sin

    def kernel(q, t):
        # Literal sum of the q^2 characters, grouped by difference.
        return (q+2*sum((q-i)*cos(2*pi*i*t) for i in range(1, q)))/q**2

    tested = 0
    for depth in range(2, 7):
        p = 3**depth
        for x in range(1, 2**prefix_test(depth), 2):
            z = x
            s = c = 0
            for j in range(1, depth+1):
                c = 3*c+(1 << s)
                z = 3*z+1
                s += (z & -z).bit_length()-1
                z //= z & -z
                if s > prefix_test(j):
                    break
                if j == depth-1:
                    prior = z
            else:
                if z >= p:
                    continue
                b = 1 << s
                assert x == -c*pow(p, -1, b) % b and z == c*pow(b, -1, p) % p
                ternary = ((p+1)/b)**2*kernel((p+1)//2, z/p)
                assert abs(ternary-1/(b*sin(pi*z/(2*p)))**2) < 1.e-11
                if prior < p//3:
                    assert 2*x < b
                    binary = kernel(b//2, x/b)
                    assert abs(binary-4/(b*sin(pi*x/b))**2) < 1.e-11
                tested += 1
    for j in range(2, 52):
        s = 3*j-1
        z = (1 << s)-5
        for _ in range(s):
            z = (3*z+1)//2 if z & 1 else z//2
        assert z == 9**j-10
    print(f"Checked both Fourier identities on {tested} small marked words and 50 opposite-end lifts.")


def signed_cycles():
    """Check the primitive frequency example at (s,M)=(3j,2j) for j>=200."""
    cycles = {1:(2, 1), -1:(1, 1), -5:(3, 2), -17:(11, 7)}
    peaks = {}
    observed = {}
    for sign in (1, -1):
        peak = 0
        for x in range(1, 513):
            y = x*sign
            counts = [0]
            entrance = None
            for t in range(666):
                if entrance is None and y in cycles:
                    entrance = t
                    period, weight = cycles[y]
                    base = y
                if entrance is not None and t == entrance+period:
                    assert y == base and counts[t]-counts[entrance] == weight
                odd = y % 2
                counts.append(counts[-1]+odd)
                y = ((3*y+1) if odd else y)//2
            assert entrance is not None and entrance < 600
            peak = max(peak, entrance)
            drift = 3*weight-2*period
            terms = set()
            for j in range(200, 200+period):
                delta = counts[3*j-1]-2*j
                assert counts[3*(j+period)-1]-2*(j+period) == delta+drift
                if drift > 0:
                    assert delta > 0
                elif drift < 0:
                    assert delta < -1
                terms.add(2*int(counts[3*j] == 2*j)-int(delta in (-1, 0)))
            assert len(terms) == 1
            term = terms.pop()
            if term:
                observed[x*sign] = term
        peaks[sign] = peak
    assert peaks == {1:91, -1:66}
    assert observed == {-5:1, -7:1, -9:1, -10:1, -13:-1, -14:-1}
    d = sum(F(v, 2*x*x) for x, v in observed.items())
    assert F("0.0169") < d/2-F(1, 1024) < d/2+F(1, 1024) < F("0.019")
    print("Both parts of the signed odd-frequency sum exceed 0.0169 at (3j,2j) for j >= 200.")


def integer_layers():
    # For each bottom row take the largest allowed parent in every cell.
    # This dominates all nonnegative arrays with nonpositive excess.
    from math import factorial
    cases = 0
    for k in range(1, 8):
        depth = k+(factorial(k) & -factorial(k)).bit_length()-1
        assert depth == 2*k-k.bit_count()
        for mass in range(1, k+1):
            for labels in itertools.combinations_with_replacement(range(depth+1), mass):
                row = [0]*(depth+1)
                for j in labels:
                    row[j] += 1
                repeats = 0
                for _ in range(depth):
                    before = sum(row)
                    row = [(a+b)//2 for a, b in zip(row, row[1:])]
                    if sum(row) == before:
                        repeats += 1
                        assert before % (1 << repeats) == 0
                    else:
                        repeats = 0
                assert row == [0]
                cases += 1
    print(f"Checked all {cases:,} nonempty bottom rows for up to seven labels.")



def complete_sums():
    """Check all words via the shortcut map and the inverse branch recursion.

    The same finite truncation in the label j is used in each character sum.
    The parity splitting identity holds at every truncation.
    """
    from cmath import exp, pi
    from functools import lru_cache

    @lru_cache(None)
    def phase(h, q):
        return exp(2j*pi*(h % q)/q)

    @lru_cache(None)
    def branch(s, m, h):
        if m < 0 or m > s:
            return 0
        if s == 0:
            return 1
        b = 1 << s
        u = h*pow(3, -1, b) % b
        return (branch(s-1, m, h % (b//2))
                + phase(-u, b)*branch(s-1, m-1, u % (b//2)))

    limit = 123
    weights = [(x, 1/x**2) for x in range(1, limit+1)]

    @lru_cache(None)
    def phi(h, q):
        return sum(weight*phase(-x*h, q) for x, weight in weights)

    def cnt(x, s):
        m = 0
        for _ in range(s):
            m += x % 2
            x = ((3*x+1) if x % 2 else x)//2
        return m

    marked = [3, 7, 11, 27, 31, 79]
    total = 0
    for s in range(1, 9):
        b = 1 << s
        words = [[] for _ in range(s+1)]
        for x in range(b):
            z, c, m = x, 0, 0
            for t in range(s):
                if z % 2:
                    c = 3*c+(1 << t)
                    z = 3*z+1
                    m += 1
                z //= 2
            p = 3**m
            assert b*z == p*x+c and x == -c*pow(p, -1, b) % b
            if m:
                assert z == c*pow(b, -1, p) % p and 0 < z < p
            words[m].append((x, z))
            total += 1
        for m, row in enumerate(words):
            plus = minus = full = excess = 0
            for h in range(b):
                direct = sum(phase(h*x, b) for x, _ in row)
                assert abs(direct-branch(s, m, h)) < 1.e-10
                full += phi(h, b)*direct/b
                if h % 2:
                    excess += 2*sum(phase(-x*h, b) for x in marked)*direct/b
                    plus += phi(h, b)*direct/b
                    minus += phi(h, b).conjugate()*direct/b
            assert abs(excess-sum(2*int(cnt(x, s) == m)-int(cnt(x, s-1) in (m-1, m))
                                  for x in marked)) < 1.e-10
            assert abs(full-sum(w for x, w in weights if cnt(x, s) == m)) < 1.e-10
            for sign, score in ((1, plus), (-1, minus)):
                exact = sum(w*((cnt(sign*x, s) == m)
                               -0.5*(cnt(sign*x, s-1) in (m-1, m))) for x, w in weights)
                assert abs(score-exact) < 1.e-10
            if m and s <= 5:
                p = 3**m
                actual = sum(w for x, w in weights for _, z in row if x % p == z)
                spectral = sum(phi(h, p)*sum(phase(h*z, p) for _, z in row)
                               for h in range(p))/p
                assert abs(actual-spectral) < 1.e-10
    print(f"Checked the complete lifts and binary recursion on all {total} words through 8 bits.")


def tail_bound():
    p = {0: 1}
    for s in range(1, 41):
        p = {k: p.get(k-1, 0)+p.get(k, 0)
             for k in range(s+1) if 3**k > 2**s}
    assert sum(p.values()) == 6402835000
    assert F(2*sum(p.values()), 2**80) < F(106, 10**16)
    # Bound c(v)=v log2(v)-(v-1)log2(v-1) by exact rational powers.
    # 1.545-c(1.545) > 0.098 and 2(1.484)-alpha-c(1.484)>0.031.
    assert 1545**1545 < 2**1447*1000**1000*545**545
    assert 1484**1484*3**1000 < 2**2937*1000**1000*484**484


def positive():
    survivors = [int(t["origin"]) for t in read("scale_survivors")]
    assert len(survivors) == len(set(survivors)) == 15
    # Compare the first part with a fresh replay of the older depth-150 table.
    found = [int(t["origin"]) for t in read("average_origins")
             if any(d == 334 for d, *_ in paths(int(t["origin"])))]
    assert found == [x for x in survivors if x <= 10**11]
    speeds = []
    for x in survivors:
        rows = [(d, t.bit_length()-1) for d, z, t, *_ in paths(x) if d >= 334]
        assert rows and x <= 2**40
        speeds.extend(F(s, d) for d, s in rows)
    assert min(speeds) == F(521, 335) > F(1545, 1000)
    print("15 survivors at depth 334. Smallest later division rate 521/335.")


def opposite():
    survivors = [int(t["origin"]) for t in read("scale_opposite")]
    assert len(survivors) == len(set(survivors)) == 14 and survivors[:3] == [1,5,17]
    cycles = {1:[1], 5:[1,2], 17:[1,1,1,2,1,1,4]}
    minimum = F(2)
    for u in survivors:
        y, s = u, 0
        assert u % 2 and u <= 2**40
        for d in range(1, 513):
            y = 3*y-1
            h = (y & -y).bit_length()-1
            y >>= h
            if u in cycles:
                vals = cycles[u]
                assert h == vals[(d-1) % len(vals)]
                if d == len(vals):
                    assert y == u
            elif d >= 334 and h > 1:
                minimum = min(minimum, F(s+1, d))
            s += h
            if 2**s > 3**d:
                assert d > 333
                break
        else:
            assert u in cycles
    assert minimum == F(524,334) > F(1545,1000)
    print("14 opposite-end survivors, with only the -5 cycle contributing in the rate band.")


if __name__ == "__main__":
    verify_bounds()
    positive()
    opposite()
    spectral()
    signed_cycles()
    complete_sums()
    integer_layers()
    tail_bound()
    band_cover()
    small_fourier()
    windows()
    if "--compiled" in sys.argv:
        small_scan()
