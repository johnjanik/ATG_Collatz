"""Integer checks of the shift-overlap note. Use --binaries after building the counters."""

import argparse
import csv
import io
import subprocess
from collections import Counter
from fractions import Fraction
from functools import cache
from math import isqrt
from pathlib import Path

from check_collatz import step
from rank_profile import calc

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def log2_interval(x):
    """Rational enclosure via the positive atanh series and a geometric tail."""

    def ln_bounds(value):
        z = (value - 1) / (value + 1)
        assert 0 <= z <= Fraction(1, 3)
        lower = 2 * sum(z**j / j for j in range(1, 29, 2))
        return lower, lower + 2 * z**29 / (29 * (1 - z * z))

    x = Fraction(x)
    e = x.numerator.bit_length() - x.denominator.bit_length()
    x /= Fraction(2) ** e
    if x < 1:
        e -= 1
        x *= 2
    low, high = ln_bounds(x)
    a, b = ln_bounds(Fraction(2))
    return e + low / b, e + high / a


def check_constants():
    # Formula (10), with all displayed terminating decimals read as rationals.
    u, t = Fraction("1.71"), Fraction("1.65")
    rho = Fraction("0.0214")
    p0 = Fraction(201897, 320000)
    assert 3**p0.numerator < 1 << p0.denominator
    upper = (
        log2_interval(1 + u)[1]
        - p0 * log2_interval(u * t)[0]
        + (1 - rho) * log2_interval((1 + t) / 2)[1]
        + rho / 32 * log2_interval((1 + t**32) / 2)[1]
    )
    assert upper < Fraction("0.90623") < Fraction(29, 32)
    a = Fraction("0.017")
    assert log2_interval(((1 + a) ** 32 + (1 - a) ** 32) / 2)[1] < Fraction("0.19708")
    # Check the transform primes and that their chosen generators
    # supply roots of the required power-of-two orders.
    for prime, root in [(998244353, 3), (3221225473, 5)]:
        assert all(prime % i for i in range(2, isqrt(prime) + 1))
        assert pow(root, (prime - 1) // 2, prime) == prime - 1
    print("Early-level exponent, split bound and transform moduli passed.")


def check_weights():
    """Verify the cardinality table with a forward recurrence for both blocks."""
    with (DATA / "weight_bounds.csv").open() as stream:
        rows = [(*map(int, r[:4]), r[4]) for r in list(csv.reader(stream))[1:]]
    assert [(m, k) for m, k, *_ in rows] == [
        (m, k)
        for m in range(1, 366)
        for k in range(m + 1)
        if 3**k >= 1 << m and 1000 * k <= 636 * m
    ]
    assert sum(m <= 268 for m, *_ in rows) == 183
    powers = [3**i for i in range(731)]

    def forward(m, offset, initial):
        counts = [1]
        for j in range(1, m + 1):
            next_counts = [0] * (j + 1)
            for i, c in enumerate(counts):
                if powers[initial + i] >= 1 << (offset + j):
                    next_counts[i] += c
                if powers[initial + i + 1] >= 1 << (offset + j):
                    next_counts[i + 1] += c
            counts = next_counts
        return counts

    first = {}
    assert sum(m <= 364 for m, *_ in rows) == 335
    for m, k, a, b, method in rows:
        assert a == forward(m, 0, 0)[k]
        assert b == sum(forward(m, m, k))
        assert a <= b <= 1 << m
        # Determine each strict inequality independently of the generator's
        # integer powers, using enclosures of the two binary logarithms.
        log_a, log_b = log2_interval(a), log2_interval(b)
        result = "unresolved"
        for label, values, limit in [
            ("moment", [32 * x + y for x, y in zip(log_a, log_b)], 30 * m),
            ("wire", [48 * x for x in log_a], 44 * m),
            (
                "power",
                [48 * x + Fraction(96, 95) * y for x, y in zip(log_a, log_b)],
                45 * m,
            ),
        ]:
            if values[1] < limit:
                result = label
                break
            assert values[0] >= limit
        assert result == method
        first.setdefault(method, (m, k))
        if (m, k) == (269, 171):
            assert a**32 * (b - a + 1) > 1 << (30 * m)
        if method == "unresolved":
            assert (m, k) == (365, 232)
            assert 48 * log_a[0] + Fraction(96, 95) * log_b[0] - 45 * m > Fraction(
                "1.870"
            )
            assert 48 * log_a[1] + Fraction(96, 95) * log_b[1] - 45 * m < Fraction(
                "1.871"
            )
    assert first == {
        "moment": (19, 12),
        "wire": (269, 171),
        "power": (350, 222),
        "unresolved": (365, 232),
    }
    print(
        "Strict price bound verified for all 335 pairs through m=364 and for (365,231)."
    )
    print("The three cardinality tests are inconclusive at (365,232).")


def sets(m, k):
    """Direct scan using integer slope comparisons."""
    q = 1 << m
    starts, x, y = 0, set(), set()
    for a in range(q):
        w, t = 0, a
        good_a = good_v = True
        for i in range(1, m + 1):
            w += t & 1
            t = step(t)
            good_a &= 3**w >= 1 << i
            good_v &= 3 ** (k + w) >= 1 << (m + i)
        if good_a and w == k:
            starts += 1
            x.add(t % q)
        if good_v:
            y.add(a)
    return starts, x, y


def direct_profile(m, k):
    starts, x, y = sets(m, k)

    @cache
    def completions(j, w):
        if 3 ** (k + w) < 1 << (m + j):
            return 0
        if j == m:
            return 1
        return completions(j + 1, w) + completions(j + 1, w + 1)

    assert completions(0, 0) == len(y)
    levels = []
    for j in range(m + 1):
        n = 1 << j
        counts = Counter((b - a) % n for a in x for b in y)
        values = [counts[i] for i in range(n)]
        levels.append(
            (
                m,
                k,
                starts,
                len(x),
                len(y),
                j,
                min(values),
                max(values),
                counts[3**k % n],
                sum(c**32 for c in values),
            )
        )
        if not j:
            continue
        # Independently check the signed formula for every sibling pair.
        for z in range(n // 2):
            total = 0
            for a in x:
                w, t = 0, a + z
                for i in range(1, j):
                    w += t & 1
                    t = step(t)
                    if 3 ** (k + w) < 1 << (m + i):
                        break
                else:
                    delta = completions(j, w + 1) - completions(j, w)
                    assert delta >= 0
                    total += delta if t & 1 else -delta
            assert total == counts[z] - counts[z + n // 2]
    return levels


def check_profiles():
    with (DATA / "rank_profile.csv").open() as f:
        rows = [tuple(map(int, row)) for row in list(csv.reader(f))[1:]]
    assert [r[:2] + (r[5],) for r in rows] == [
        (m, k, j)
        for m, k, depth in [(10, 7, 10), (19, 12, 19), (30, 19, 30)]
        for j in range(depth + 1)
    ]
    assert rows[:11] == direct_profile(10, 7)
    last_mass, last_counts = 0, None
    for m, k, starts, x, y, j, lo, hi, one, mass in rows:
        assert 0 < x <= starts and 0 <= lo <= one <= hi
        assert (lo << j) <= x * y <= (hi << j)
        assert (x * y) ** 32 <= mass << (31 * j) <= (hi << j) ** 32
        if j:
            assert last_mass <= mass << 31
            assert last_counts == (starts, x, y)
        last_mass = mass
        last_counts = (starts, x, y)
    m, k, starts, x, y, j, lo, hi, one, mass = rows[-1]
    assert (m, k, j) == (30, 19, 30)
    assert (starts, x, y) == (1900470, 1900411, 14048738)
    assert (lo, hi, one) == (24077, 25695, 25069)
    assert rows[-2][6:9] == tuple(2 * t for t in (lo, hi, one))
    assert rows[-2][-1] == mass << 31
    ratio_32 = Fraction(mass << (31 * m), (x * y) ** 32)
    assert Fraction(10004607, 10**7) ** 32 < ratio_32 < Fraction(10004608, 10**7) ** 32
    print("Exact profile checks and all signed differences at m=10 passed.")
    return next(r for r in rows if r[0] == 19 and r[5] == 19)


def read_histogram(f):
    table = {}
    for kind, r, c, n in list(csv.reader(f))[1:]:
        key = (kind, int(r), int(c))
        assert key not in table
        table[key] = int(n)
    return table


def certify(profile):
    with (DATA / "overlap_19_12.csv").open() as f:
        table = read_histogram(f)
    m, k, starts, x, y, j, lo, hi, one, mass = profile
    assert (m, k, j, one) == (19, 12, 19, 81)
    period, cut, cap = 1 << 18, 86, 45
    g = (1 << m) // period
    for key, expected in {
        "m": m,
        "k": k,
        "starts": starts,
        "X": x,
        "Y": y,
        "period": period,
        "cutoff": cut,
        "cap": cap,
    }.items():
        assert table.pop((key, 0, 0)) == expected
    freq = {r: n for (kind, r, c), n in table.items() if kind == "cosets"}
    assert (min(freq), max(freq)) == (lo, hi)
    assert sum(freq.values()) == period
    assert g * sum(n * r for r, n in freq.items()) == x * y
    upper = sum(n * r**32 for r, n in freq.items())
    assert g * upper == mass
    active = {r: n for r, n in freq.items() if r >= cut}
    count = sum(active.values())
    assert count == 27054
    loss = Fraction(0)
    rows, cols = Counter(), Counter()
    for (kind, r, c), n in table.items():
        assert n > 0
        if kind == "cosets":
            assert c == 0
            continue
        assert r in active and 0 <= c <= r
        if kind == "rows":
            rows[r] += n
        else:
            assert kind == "columns" or (kind == "column_bound" and c <= cap)
            cols[r] += n
        loss += Fraction(n * c**48, r**16)
    for r, n in active.items():
        assert rows[r] == n * (count - 1)
        assert cols[r] == n * (count * g - 1)
    kept = sum(n * r**32 for r, n in active.items())
    assert 92131 * upper < 100000 * kept < 92132 * upper
    assert 1382 * upper < 100000 * loss < 1383 * upper
    lower = kept - loss
    # 1000 P lies between 500 log2(g^2 L^3) and 500 log2(g^2 U^3).
    test = g**2 * lower**3
    assert test.numerator**500 > test.denominator**500 << 336014
    assert (g**2 * upper**3) ** 500 < 1 << 336225
    print(
        "Histogram totals, rank mass and rational bounds passed: 336.014 < P < 336.225."
    )


def direct_histogram(m, k, cut, cap):
    """Explicit ordered pairs, with no symmetry or bitset optimizations."""
    starts, x, y = sets(m, k)
    q = 1 << m
    period = next(d for d in range(1, q + 1) if {(b + d) % q for b in y} == y)
    table = Counter(
        {
            (name, 0, 0): val
            for name, val in {
                "m": m,
                "k": k,
                "starts": starts,
                "X": len(x),
                "Y": len(y),
                "period": period,
                "cutoff": cut,
                "cap": cap,
            }.items()
        }
    )
    rows = [{a for a in x if (a + s) % q in y} for s in range(q)]
    cols = [{(a + s) % q for a in row} for s, row in enumerate(rows)]
    for s in range(period):
        r = len(rows[s])
        table["cosets", r, 0] += 1
        if r < cut:
            continue
        for t in range(q):
            if t == s or len(rows[t]) < cut:
                continue
            if t < period:
                table["rows", r, len(rows[s] & rows[t])] += 1
            a = len(x & {(b + t - s) % q for b in x})
            c = len(cols[s] & cols[t])
            if 0 < a <= cap:
                bound = min(a, r, len(cols[t]))
                assert c <= bound
                table["column_bound", r, bound] += 1
            else:
                table["columns", r, c] += 1
    return dict(table)


def check_counters():
    for m, k, cut, cap in [(6, 4, 1, 0), (8, 6, 1, 2), (9, 6, 2, 5), (9, 8, 1, 1)]:
        output = subprocess.check_output(
            [ROOT / "build/overlap_counts", *map(str, (m, k, cut, cap))], text=True
        )
        assert read_histogram(io.StringIO(output)) == direct_histogram(m, k, cut, cap)
        levels = direct_profile(m, k)
        assert calc(m, k, m) == levels
        assert calc(m, k, m - 3) == levels[:-3]
    print("Both counters matched independent small direct enumerations.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binaries", action="store_true")
    if not __debug__:
        raise RuntimeError("Run the checks without -O.")
    args = parser.parse_args()
    check_constants()
    check_weights()
    certify(check_profiles())
    if args.binaries:
        check_counters()
