"""Independent elementary checks for Positive returns to the Collatz solenoid."""

import argparse
import csv
from collections import Counter, defaultdict
from itertools import product
from math import comb, log, log2, sqrt
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "data/return_sieve.csv"
COLUMNS = ("bits split odd prefixes distinct allowed_trits tested after_4 after_12 "
           "after_32 jumps max_jumps first_max").split()


def step(x):
    return (3*x+1)//2 if x % 2 else x//2


def run(x, steps):
    count = 0
    for _ in range(steps):
        count += x % 2
        x = step(x)
    return count, x


def affine(v):
    b = d = 0
    for i, bit in enumerate(v):
        if bit:
            b = 3*b + 2**i
            d += 1
    return d, b


def check_constants():
    alpha = log2(3)
    c = 2/(2-alpha)
    low, high = [(1+1/(i-c))/alpha for i in (40, 20)]
    assert low < 2/3 < high
    assert 3.965318 < (alpha-high)/((alpha-1)**2*high) < 3.965319
    assert 20-c > 15.18
    assert (1+sqrt(3))/(2*sqrt(2)) < .98
    assert .9599/alpha > .605
    assert -.605*log2(.605)-.395*log2(.395) < .968
    assert 2**(-101/2)/(3*log(2)) < .0001
    assert (1+50*log(2))/(3*log(2)) < 18
    a = 2**(-.5)
    s = a**101*(101/(1-a)+a/(1-a)**2)
    s += sum(2**(-101*d)/(1-2**(-d)) for d in (.04, .032))
    assert 2*s/(3*log(2)) < 7
    assert -30/alpha - 1 > -30 and -3/alpha + 1 < 0
    assert 1.001**3 + (alpha-1.9)/10 < .99
    for k in range(1, 33):
        for d in range(k+1):
            if 3**d < 2**k:
                assert (3*4096+k)*3**d < 3*4096*2**k
    assert 2**43*3**32 < 2**(62+32) and 3**12 < 2**(8+12)
    # The prefix and jump intermediates also fit their arithmetic types.
    assert 3**32 < 2**63 and 3**12 < 2**32
    print("Speed endpoints, intercept contraction, error series, strip and integer limits OK")


def shell_counts(b):
    """Numerators of the height-shell bounds in Theorem 15."""
    unit = 2**(b-5)
    levels = []
    for h in range(b-6, b-2):
        error = 3**h // 2**h
        # A full slab has length 2^h. Only include weights for which even
        # the last slab can arrive at the lowest allowed output.
        powers = []
        size = 1
        power = 1
        for w in range(h+1):
            if 3*((2**(b+1-h))*power + error) >= 2**b:
                powers.append((power, size))
            size = size*(h-w)//(w+1)
            power *= 3
        row = []
        for j in range(32, 64):
            last = ((j+1)*unit+2**h-1)//2**h
            cutoff = (j*unit-1)//3-error
            assert cutoff >= 0
            count = h  # finite-segment end effect
            for p, size in powers:
                length = max(0, last-cutoff//p)
                count += (length-length//3)*size
            row.append(count)
        levels.append(row)
    return [min(column) for column in zip(*levels)]


def check_shells():
    # Integrate the bound for states in [v/3, v) against 3 dv/(2 v^2).
    from fractions import Fraction as F
    total = F(1, 2**42)  # prefix through the first odd shortcut
    for b in range(43, 400):
        unit = 2**(b-5)
        for j, count in enumerate(shell_counts(b), 32):
            total += F(3*count, 2*j*(j+1)*unit)
    a = F(16, 15)
    assert 3**5 < 2**8 and a**15 < 3
    assert (1+a**8)/(2*a**5) < F(97, 100)
    assert 12*3**401 < 2**801
    total += 5*F(97, 100)**400/F(3, 100) + F(401+1, 2**400)
    assert total < F(11, 10)
    assert 2*(F(1, 3)+F(1, 81)) > F(69, 100)
    assert (total+F(1, 2**43))/(4*F(69, 100)) < F(2, 5)
    # log2(129/128) < .012 and 1.58 < log2(3) < 1.585.
    assert 129**250 < 2**3*128**250
    assert 3**50 > 2**79 and 3**200 < 2**317
    # The admissible phases in Figure 3, using exact powers for .412 = 103/250.
    allowed = []
    for e in range(240, 281):
        x = 2**(e-3)
        y = 1
        while 3*y <= x:
            y *= 3
        exact = x**250 <= (y**250 << 103)
        assert exact == ((e-3) % log2(3) <= .412)
        if exact:
            allowed.append(e)
    assert allowed == [241, 244, 249, 252, 257, 260, 263, 268, 271, 276, 279]
    assert all(b-a >= 3 for a, b in zip(allowed, allowed[1:]))
    # Direct finite check on short, distinct segments consisting of 3-adic units.
    paths = []
    for x in (25, 27, 31, 97, 703, 6171, 77031, 837799):
        path = []
        while x != 1:
            if x % 3:
                path.append(x)
            x = step(x)
        paths.append(path)
    for b in range(8, 19):
        for j, count in enumerate(shell_counts(b), 32):
            for v in (j*2**(b-5), (j+1)*2**(b-5)):
                for path in paths:
                    assert sum(v <= 3*x and x < v for x in path) <= count
    print(f"Integrated shell bound on reciprocal sum {float(total):.9f} and correction < 0.40")


def next_pair(d, b, u):
    """Update the integral intercept by clearing the two rational denominators."""
    v = (b + u) % 2
    e = d+v-u
    shift = max(0, -d, -e)
    numerator = 3**(shift+v+min(0, d))*b + v*3**shift-u*3**(e+shift)
    denominator = 2*3**(shift+min(0, e))
    assert numerator % denominator == 0
    return e, numerator//denominator


def check_pairs():
    t = 13
    for h in (-81, -4, -1, 0, 1, 3, 18, 121):
        # Compare all joint states with the independent-bit transition law.
        counts = Counter({(0, h): 1})
        for i in range(1, t+1):
            after = Counter()
            for (d, b), size in counts.items():
                for u in (0, 1):
                    after[next_pair(d, b, u)] += size
            counts = after
            if h == 1:
                assert 2**i - counts[0, 0] >= comb(i, i//2)
        direct = Counter()
        for x in range(2**t, 2**(t+1)):
            d, z = run(x, t)
            e, y = run(x+h, t)
            D = e-d
            direct[D, 3**max(0, -D)*y - 3**max(0, D)*z] += 1
        assert counts == direct
    mixed = 0
    for l in range(7):
        for q in (1, 3, 5, 9, 15, 27):
            Q = (2**l)*q
            for a in range(1, Q+1):
                w, y = run(a, l)
                H = q*3**w
                assert 1 <= y <= 2*H
                for u in (1, 3, 17, 239):
                    assert run(a+Q*u, l) == (w, y+H*u)
                mixed += 1
    print(f"Pair transition law matched {8*2**t:,} pairs and {mixed:,} progression identities")


def check_inverse():
    # Test all candidate short inverse words through the *forward* affine identity.
    keep = set(range(243))
    for k in range(1, 8):
        for v in product((0, 1), repeat=k):
            d, b = affine(v)
            if d > 5 or 3**d <= 2**k:
                continue
            for y in range(1, 244):
                numerator = 2**k*y-b
                if numerator % 3**d == 0:
                    x = numerator//3**d
                    assert 1 <= x < y and run(x, k) == (d, y)
                    keep.discard(y % 243)
    assert len(keep) == 132
    # At fixed E the equation must give exactly the same primary visits
    # as direct enumeration, including the ordinary (pre-repeat) stopping rule.
    for length in range(1, 12):
        direct, inverse = set(), set()
        for n in range(1, 1025):
            seen = set()
            y = n
            d = e = 0
            while y != 1 and y not in seen:
                if e == length:
                    if 8*y < n <= 16*y:
                        direct.add((n, d, y))
                    break
                seen.add(y)
                if y % 2:
                    y = 3*y+1
                    d += 1
                else:
                    y //= 2
                    e += 1
        for v in product((0, 1), repeat=length):
            d, b = affine(v)
            for y in range(2, 129):
                n, r = divmod(2**length*y-b, 3**d)
                if r or not 8*y < n <= min(16*y, 1024):
                    continue
                x = n
                seen = set()
                for bit in v:
                    assert x % 2 == bit
                    if x in seen or x == 1:
                        break
                    seen.add(x)
                    if bit:
                        x = 3*x+1
                        if x in seen:
                            break
                        seen.add(x)
                    x //= 2
                else:
                    assert x == y
                    if y not in seen:
                        inverse.add((n, d, y))
        assert inverse == direct
    print("Inverse filter from forward words and primary visit counts through eleven steps OK")
    return keep


def prefix_counts(split):
    counts = Counter({0: 1})
    for k in range(1, split+1):
        counts = Counter({d: counts[d]+counts[d-1] for d in range(k+1)
                          if 3**d > 2**k and counts[d]+counts[d-1]})
    return counts


def lift(x, split):
    y, d = x, 0
    for k in range(1, split+1):
        d += y % 2
        if 3**d <= 2**k:
            return None
        y = step(y)
    return d, y


def jumps(x, split):
    # No block table. Walk one step at a time and inspect every twelfth endpoint.
    y = x
    for _ in range(split):
        y = step(y)
    for i in range(2041):
        if i % 12 == 0 and y < x:
            return i//12
        y = step(y)
    raise ValueError(f"Descent not found from {x}")


def read_rows(stream):
    reader = csv.DictReader(stream)
    assert reader.fieldnames == COLUMNS
    return [{k: int(n) for k, n in row.items()} for row in reader]


def check_diameter():
    # In the strict-gain prefixes the separation of two starts is a multiple
    # of four. Bound the range of B exactly and enumerate only the possible
    # larger intercepts in a pair at that separation.
    k = 32
    exceptional = []
    for d in prefix_counts(k):
        top = [min((3**i).bit_length()-1, k-d+i) for i in range(d)]
        terms = [3**(d-1-i) for i in range(d)]
        lo = sum(2**i*t for i, t in enumerate(terms))
        hi = sum(2**j*t for j, t in zip(top, terms))
        if hi-lo < 4*3**d:
            continue
        assert d == 21 and hi-lo < 8*3**d

        def search(i, lower, budget, b):
            if i == d:
                x = (-b*pow(3**d, -1, 2**k)) % 2**k
                y = (3**d*x+b)//2**k
                assert lift(x, k) == (d, y)
                assert lift(x+4, k) != (d, y)
                exceptional.append((x, b))
                return
            for j in range(lower, top[i]+1):
                loss = (2**top[i]-2**j)*terms[i]
                if loss <= budget:
                    search(i+1, j+1, budget-loss, b+2**j*terms[i])

        search(0, 0, hi-lo-4*3**d, 0)
    assert len(set(exceptional)) == len(exceptional) == 12
    print("All twelve possible larger intercepts checked independently of the sort")


def check_table(keep):
    with TABLE.open() as stream:
        rows = read_rows(stream)
    counts = prefix_counts(32)
    assert [r["odd"] for r in rows] == list(counts)
    for row in rows:
        d, x = row["odd"], row["first_max"]
        assert (row["bits"], row["split"], row["allowed_trits"]) == (43, 32, len(keep))
        assert counts[d] == row["prefixes"] == row["distinct"]
        assert 4096 <= x < 2**43 and x % 243 in keep
        assert lift(x, 32)[0] == d and jumps(x, 32) == row["max_jumps"]
        assert row["tested"] >= row["after_4"] >= row["after_12"] >= row["after_32"]
        assert row["tested"] <= row["jumps"] <= row["tested"]*row["max_jumps"]
        low = (2048//243)*len(keep)
        assert low*counts[d]-4096 <= row["tested"] <= (low+len(keep))*counts[d]
    assert [sum(r[k] for r in rows) for k in ("prefixes", "tested", "after_4",
            "after_12", "after_32", "jumps")] == [41347483, 45998820999,
            4627977593, 56923752, 4950, 108546622167]
    assert max((r["max_jumps"], -r["first_max"]) for r in rows) == (50, -2500922855259)
    print("Archived word counts, totals and all twelve row maxima checked")


def check_compiled(keep, bits, split):
    process = subprocess.run([str(ROOT/"build/return_sieve"), str(bits), str(split)],
                             text=True, capture_output=True, check=True)
    got = read_rows(process.stdout.splitlines())
    candidates = {}
    for a in range(2**split):
        key = lift(a, split)
        if key is not None:
            candidates.setdefault(key, a)
    counts = prefix_counts(split)
    distinct = Counter(d for d, y in candidates)
    tests = defaultdict(list)
    # Independently verify convergence of every label in this range, then
    # classify each label without using a CRT progression or jump table.
    for x in range(2, 2**bits):
        y = x
        for _ in range(2048):
            y = step(y)
            if y < x:
                break
        assert y < x
        if x < 4096 or x % 243 not in keep:
            continue
        a = x % 2**split
        key = lift(a, split)
        if key is not None and candidates[key] == a:
            tests[key[0]].append((jumps(x, split), x))
    expected = []
    for d, size in counts.items():
        values = [n for n, x in tests[d]]
        most, negx = max(((n, -x) for n, x in tests[d]), default=(0, 0))
        row = [bits, split, d, size, distinct[d], len(keep), len(values),
               *(sum(n > j for n in values) for j in (4, 12, 32)),
               sum(values), most, -negx]
        expected.append(dict(zip(COLUMNS, row)))
    assert got == expected
    print(f"Compiled sieve matched direct enumeration below 2^{bits} at split {split}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--compiled", action="store_true")
    args = parser.parse_args()
    check_constants()
    check_shells()
    check_pairs()
    keep = check_inverse()
    check_diameter()
    check_table(keep)
    if args.compiled:
        for bits, split in ((14, 8), (16, 10), (18, 13), (17, 17)):
            check_compiled(keep, bits, split)


if __name__ == "__main__":
    main()
