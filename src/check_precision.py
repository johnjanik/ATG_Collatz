"""Independent integer tests of the two precision trees and the boundary estimate."""

import csv
import hashlib
import itertools
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def rows(name):
    with (ROOT / "data" / (name + ".csv")).open() as source:
        for row in csv.DictReader(source):
            yield {k: int(v) for k, v in row.items()}


def even_odd(z):
    return (3*z + 1)//2 if z & 1 else z//2


def word(x, steps, constant=1):
    z, c, k, bits = x, 0, 0, []
    for t in range(steps):
        u = z % 2
        bits.append(u)
        if u:
            z = 3*z + constant
            k += 1
            c = 3*c + (constant << t)
        z //= 2
    return z, c, k, tuple(bits)


def valuation(a, p, max_depth):
    return sum(a % (p**i) == 0 for i in range(1, max_depth+1))


def matrix_test():
    # All ordered pairs including unequal lengths and the identity.
    # Directly enumerate images modulo the two primary factors of the LCM.
    for p, size in [(2, 8), (3, 27)]:
        for active in (True, False):
            records = []
            for s in range(4):
                for x in range(1 << s):
                    y, c, k, _ = word(x, s)
                    a, b, slope = 3**k, 1 << s, c
                    if (p == 2) == active:
                        a, b, slope = b, a, -slope
                    depth, label = (s, x) if p == 2 else (k, y)
                    points = {((a*i+slope*j) % size, (b*j) % size)
                              for i, j in itertools.product(range(size), repeat=2)}
                    assert len(points)*p**depth == size*size
                    records.append((depth, label, points))
            for (k, x, U), (l, y, V) in itertools.product(records, repeat=2):
                r = valuation(x-y, p, min(k, l)) if active else min(k, l)
                assert len(U & V)*p**(k+l-r) == size*size
    print("Enumerated both image lattices for all 225 ordered pairs through length 3.")


def pair_test():
    actual = {}
    for x in range(1, 512, 2):
        z, c, k, bits = word(x, 9)
        if k != 6 or not z & 1 or z >= 729:
            continue
        if any(3**sum(bits[:i]) < 1 << i for i in range(1, 10)):
            continue
        t = [i for i, b in enumerate(bits) if b] + [9]
        values = int("".join(str(j-i) for i, j in zip(t, t[1:])))
        actual[x] = values, z, c
    pairs = list(rows("precision_pairs"))
    assert len(pairs) == 49 and len(actual) == 7
    assert {(u["x"], u["x2"]) for u in pairs} == set(itertools.product(actual, repeat=2))
    distances = {}
    for u in pairs:
        a, b = u["x"], u["x2"]
        assert actual[a] == (u["word"], u["y"], u["C"])
        assert actual[b] == (u["other"], u["y2"], u["C2"])
        shared = 0
        x, y = a, b
        while shared < 9 and x % 2 == y % 2:
            x, y = even_odd(x), even_odd(y)
            shared += 1
        r = valuation(actual[a][2]-actual[b][2], 3, 6)
        assert (shared, r) == (u["bits"], u["trits"])
        assert (u["reverse_rank"] << shared) == 4**9 * 3**6
        assert u["forward_rank"] * 3**r == 512 * 9**6
        distances[a, b] = (9-shared, 6-r)
    a, b, c, d = 63, 71, 223, 303
    sums = [tuple(map(sum, zip(distances[i, j], distances[k, l])))
            for i, j, k, l in [(a, b, c, d), (a, c, b, d), (a, d, b, c)]]
    assert sums == [(11, 10), (10, 10), (11, 7)]
    for constant, expected in [(1, [19, 29, 11, 17, 13, 5, 1]), (5, [19, 31, 49, 19])]:
        for x, y in zip(expected, expected[1:]):
            z = 3*x+constant
            assert z//(z & -z) == y
    print("Checked all 49 word pairs, the four-point witness and both marked orbits.")


def column_test():
    # Check the collision obstruction even for differences unrelated to any
    # common context. A centered representative >= 2^r in absolute value
    # rules out every pair of least binary inputs.
    m, l, length = 400, 3, 21
    r, k = 42 + 3*m, 28 + 2*m
    assert 170 * 9**l < 1 << length and (10 << r)*9**(2*l) < 9**m
    trans = [0]
    for i in range(l):
        trans = [9*x+(c << (3*i)) for x in trans for c in (5, 7, 10)]
    diffs = {x-y for x in trans for y in trans if x > y}
    assert len(set(trans)) == 27
    good = []
    for j in range(m-l+1):
        # Cancel the fixed binary factor 2^(42+3j) and all odd suffix factors.
        size = 1 << (3*(m-j) + length)
        weight = pow(3**(28+2*(j+l)), -1, size)
        residues = [(weight*d) % size for d in diffs]
        if all(min(t, size-t) >= 1 << (3*(m-j)) for t in residues):
            good.append(j)
    assert good
    print(f"Ruled out every collision in {len(good)} of {m-l+1} positions for 27 triples.")


def inverse(bits):
    z = 0
    size = 1
    for b in reversed(bits):
        size *= 2
        z *= 2
        if b:
            z -= 1
            z = (z + (-z*size % 3)*size)//3
        assert 0 <= z < size
    return z


def verify(row):
    m, index = row["tiles"], row["stream"]
    raw = hashlib.shake_256(("Collatz/%d/%d" % (m, index)).encode()).digest(m)
    w = "110"*14 + "".join(("110", "101", "011")[a % 3] for a in raw)
    r, k, M, n = len(w), w.count("1"), row["depth"], row["run"]
    assert r == row["divisions"] and M == k+10 and n == M//1000
    assert row["extra_bits"] == 3*m//50 and row["group"] == 3*m//200
    x = inverse(list(map(int, w)))
    assert x.bit_length() == row["input_bits"] and x % 65536 == row["last16"]
    y, _, _, bits = word(x, r)
    assert "".join(map(str, bits)) == w
    assert word(y, row["extra_bits"])[2] == row["extra_odds"] >= n+22
    # Follow the odd map directly, recording all minima up to the cut 2.1.
    z = x
    s = 0
    p = 1
    low, tail = [], {}
    for t in range(M+n+12):
        if 10*p <= 21 << s:
            low.append((t, s))
        if t >= M:
            tail[t] = z, s, p
        z = 3*z+1
        v = (z & -z).bit_length()-1
        s += v
        z >>= v
        p *= 3
    assert low == [(0,0), (1,1), (2,3), (3,4), (4,6), (5,7), (6,9),
                   (8,12), (10,15), (12,18)]
    for d in range(M, M+n):
        for i in range(0, 13, 2):
            z, s, p = tail[d+i]
            assert 1488*d <= 1000*(s-3*i//2) <= 1541*d and z < 3**d
            assert 20*z << s < 21*x*p
            assert (10*z*9**(i//2)) << s < 21*x*p*8**(i//2)
    # Theorem 6 independently, via 12 boundary differences across all depths.
    total, unit = 0, 1 << (m//3)
    for t in range(12):
        z, s, p = tail[M+t]
        y, u, q = tail[M+n+t]
        j = t//2+1
        gap = ((p*y) << u) - ((q*z) << s)
        assert gap > 0
        total += (147*x*x*unit*8**j*gap)//((100*n*9**j*z*y) << (s+u))
    e = row["lower_exponent"]
    assert e+1 == row["upper_exponent"]
    assert total << (e+1) > unit > (total+12) << e
    assert (n**25 << M) < 1 << (25*e)
    # Check the switch in H by summing the positive increments of A.
    # The final interval reaches 2h even at H=0.76x.
    g = row["strip_exponent"]
    mass = sum(3**(M+n+1-j) << tail[j][1] for j in range(M, M+n+1))
    assert mass << g < 4*3**(M+n+1) < mass << (g+1)
    assert 25*9**7 > 57*8**7
    assert 100*(M+n+12) < x
    print(f"M={M}, n={n}, boundary exponent strictly between {e} and {e+1}.")


def gap_test():
    # Compare direct clipping with the positive decomposition on genuine runs,
    # including missing minima and a clipped terminal edge. The rational band
    # brackets follow from the enclosures in check_suffix.py, with delta=1/50.
    from fractions import Fraction as F

    origins = [a["origin"] for a in rows("average_origins")]
    M, n = 150, 3
    interval = range(M, M+n)
    for d in interval:
        assert 14670109*d//10**7 == 14670119*d//10**7
        assert 15611555*d//10**7 == 15611567*d//10**7
    counts = dict(runs=0, exact=0, skipped=0, edge=0)
    for x in origins[::137]:
        values, clocks, gains = [x], [0], [F(1)]
        for j in range(1, 2*M+n):
            t = 3*values[-1]+1
            v = (t & -t).bit_length()-1
            values.append(t >> v)
            clocks.append(clocks[-1]+v)
            gains.append(F(3**j, 1 << clocks[-1]))
        A = [a/b for a, b in zip(values, gains)]
        h = 101*F(x, 100)
        H = 2*h/3
        kept = {}
        for i in range(M+1):
            # A later left end cannot move into the slice.
            if gains[i]*A[i+M] >= 2*h:
                continue
            if not all(14670109*d <= (clocks[i+d]-clocks[i])*10**7 <= 15611567*d
                       and values[i+d] < 3**d for d in interval):
                continue
            f = min(gains[i+1:i+M+1])
            if f <= gains[i] or gains[i]*A[i+M] <= H:
                continue
            assert all(gains[i+d] > f for d in interval)
            kept[i] = f
        if 0 not in kept or not A[M+n-1] <= h < kept[0]*A[M]:
            continue
        counts["runs"] += 1
        loss = []
        for d in interval:
            visible = [i for i in kept if gains[i]*A[i+d] < 2*h]
            direct = 1-sum(2*h*(1/max(h,gains[i]*A[i+d])-1/min(2*h,kept[i]*A[i+d]))
                           for i in visible)
            q = visible[-1]
            edge = max(F(0), 2*h/(kept[q]*A[d+q])-1)
            counts["edge"] += edge > 0
            formula = lower = F(0)
            for i, j in itertools.pairwise(visible):
                skip = gains[j]/kept[i]-1
                assert skip >= 0
                counts["skipped" if skip else "exact"] += 1
                formula += 2*h*skip/(gains[j]*A[d+i])
                lower += skip
                for t in range(i, j):
                    term = F(1, 3*values[d+t])
                    lower += term
                    formula += 2*h*term/(gains[j]*A[d+t+1])
            assert direct == edge + formula and lower <= formula <= 2*lower
            loss.append(direct)
        for i, j in itertools.combinations(range(n), 2):
            rho = min(A[M+i+t]/A[M+j+t] for t in kept)
            assert abs(loss[i]-loss[j]) <= 2*(1-rho)
    assert all(counts.values())
    print(f"Checked clipped reciprocal intervals and boundary motion: {counts}.")



def fixed_cutoff():
    origins = [a["origin"] for a in rows("average_origins")]
    assert len(set(origins)) == len(origins) == 64285 and max(origins) <= 10**11
    powers = [3**d for d in range(513)]
    last = []
    for x in origins:
        z, s = x, 0
        for i in range(1, 513):
            z = 3*z+1
            v = (z & -z).bit_length()-1
            z >>= v
            s += v
            if powers[i] < 1 << s:
                assert i > 150
                last.append((i-1, x))
                break
        else:
            raise AssertionError(x)
    assert sorted(last)[-3:] == [(343, 21751218587), (344, 12235060455), (344, 14500812391)]
    a, b = 12235060455, 14500812391
    y, _, k, _ = word(a, 547)
    z, _, l, _ = word(b, 547)
    assert k == l == 345 and (y, z) == (10740669913, 12729682859)
    assert 3**345 < 2**547 and valuation(b-a, 2, 547) == 7 and (z-y) % 3
    island = {r["n"] for r in rows("island_starts")}
    assert {a, b} <= island
    print("Replayed 64,285 origins. Last surviving depth 344, attained twice.")


if __name__ == "__main__":
    matrix_test()
    pair_test()
    column_test()
    for record in rows("precision_runs"):
        verify(record)
    gap_test()
    fixed_cutoff()
