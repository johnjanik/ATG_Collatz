"""Independent integer and rational checks for the recovery note."""

import csv
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def table(name):
    with (ROOT / "data" / (name + ".csv")).open() as file:
        rows = csv.reader(file)
        next(rows)
        return [tuple(map(int, r)) for r in rows]


def step(x):
    return (3 * x + 1) // 2 if x & 1 else x // 2


def census():
    # The nearest integer to 20 log_2(10^11) is 731.
    assert 2**1461 < 10**440 < 2**1463
    assert 2**36 < 10**11 < 2**37
    starts = table("island_starts")
    scales = {k: (b, count, total) for k, b, count, total, *_ in table("island_scales")}
    results = table("recovery")
    expected = []
    for k, raised, first in [(729, 124, 92), (731, 120, 76), (740, 63, 48)]:
        b, count, total = scales[k]
        assert 3 ** (2 * b - 1) < 4**k < 3 ** (2 * b + 1)
        for n, _, _, _, delay, odd, maximum, _ in starts:
            if delay <= k:
                continue
            below, inside = [], []
            y, w = n, 0
            peak, location = n, 0
            for e in range(delay):
                assert y > 1
                buf = [(y, w)]
                if y & 1:
                    w += 1
                    buf.append((3 * y + 1, w))
                for x, o in buf:
                    if x > peak:
                        peak, location = x, e
                    if e < k:
                        below.append(x)
                    else:
                        assert e < 2 * k and -30 * k <= k * o - b * e < 0
                        inside.append(x)
                y = step(y)
            assert y == 1 and w == odd and peak == maximum
            expected.append(
                (
                    k,
                    n,
                    min(below),
                    inside[0],
                    max(inside),
                    len(inside),
                    location,
                    peak,
                    delay,
                    w,
                )
            )
        group = [r for r in expected if r[0] == k]
        assert len(group) == count and sum(r[5] for r in group) == total
        assert sum(r[4] > r[2] for r in group) == raised
        assert sum(r[3] > r[2] for r in group) == first
        assert all(16 * r[4] < r[1] for r in group)
        if k == 731:
            assert all(2_000_000 * r[4] < 3 * r[1] for r in group)
            assert max(F(r[4], r[2]) for r in group) == F(9232, 103)
    assert expected == results
    print("Replayed", len(results), "records and all three counts of recoveries.")


def covers():
    # Reconstruct all links from the odd part of each member. No scan for
    # candidate members by repeated doubling, as used in the generator.
    starts = [row[0] for row in table("island_starts")]
    expected = []
    families = {}
    traces = {}
    for a in starts:
        x = a
        states = {}
        hits = set()
        i = w = 0
        while x != 1:
            states[x] = i
            if i >= 729:
                hits.add((i, w))
            if x % 2:
                w += 1
                if i >= 729:
                    hits.add((i, w))
            x = step(x)
            i += 1
        traces[a] = hits
        families[a] = set()
        for n in starts:
            odd = n // (n & -n)
            power = (n & -n).bit_length() - 1
            matches = [
                (states[odd << s], power - s)
                for s in range(power + 1)
                if odd << s in states
            ]
            if matches:
                families[a].add(n)
                expected.append((a, n, *min(matches)))
    assert expected == table("recovery_witnesses") and len(expected) == 1569

    best = {
        729: [196, 236, 245, 249, 250, 251],
        731: [184, 215, 224, 228, 229, 230],
        740: [114, 129, 136, 140, 141, 142],
    }
    covers = table("recovery_covers")
    assert [(r[0], r[1]) for r in covers] == [(k, i) for k in best for i in range(1, 7)]
    for k in best:
        per_start = {
            a: frozenset((i, w) for i, w in traces[a] if i >= k) for a in starts
        }
        sources = {a for a in starts if per_start[a]}
        masks = {
            a: frozenset().union(*(per_start[n] for n in families[a])) for a in sources
        }
        distinct = set(masks.values())
        maximal = [m for m in distinct if not any(m < y for y in distinct)]
        size = len(set().union(*per_start.values()))
        for row in covers:
            if row[0] != k:
                continue
            _, i, num, total, largest, members, count, *seeds = row
            assert (num, total, largest) == (len(sources), len(distinct), len(maximal))
            assert len(set(seeds[:i]) & sources) == i and not any(seeds[i:])
            assert (
                len(set().union(*(families[a] for a in seeds[:i])) & sources) == members
            )
            assert len(set().union(*(masks[a] for a in seeds[:i]))) == count
            assert count == max(len(set().union(*z)) for z in combinations(maximal, i))
            assert count == best[k][i - 1] and (count == size) == (i == 6)
    print("Verified every suffix witness and all 18 optimal coverage counts.")


def suffixes():
    # Test the suffix argument for both parities on recorded terminating paths.
    # Use the first and last predecessor of each weight, then prepend extra
    # divisions at both ends of the available padding range.
    examples = 0
    for a in (75128138247, 36211143151, 12235060455):
        x = a
        trace = []
        while x != 10:
            assert x > 1
            trace.append(x)
            x = step(x)
        for target in (10, 5):
            assert x == target
            trace.append(x)
            j = 0
            blocks = {}
            for e, y in enumerate(reversed(trace)):
                if e:
                    j += y % 2
                blocks.setdefault(j, []).append((e, y))
            assert len(blocks) == j + 1
            for weight, choices in blocks.items():
                for e, y in {choices[0], choices[-1]}:
                    for padding in {0, (10**11 // y).bit_length() - 1}:
                        if padding < 0:
                            continue
                        z = y << padding
                        assert z * 3**weight <= target << (e + padding)
                        # Any padding preserves the path even if y is above
                        # the original cutoff. Test the exact forward counts.
                        w = 0
                        for _ in range(e + padding):
                            assert z > 1
                            w += z % 2
                            z = step(z)
                        assert z == target and w == weight
                        examples += 1
            x = step(x)

    # One all-odd path supplies every eligible row over 61 consecutive
    # columns. This checks the algebra, outside the logarithmic sample regime.
    k, b = 729, 460
    initial = (1 << 500) - 1
    chain = [initial]
    for _ in range(500):
        chain.append(step(chain[-1]))
    final = chain[-1]
    assert final == 3**500 - 1
    columns = 0
    for e in range(729, 790):
        rows = set()
        for odd in range(501):
            if not -30 * k <= k * odd - b * e < 0:
                continue
            y = chain[500 - odd]
            z = y << (e - odd)
            assert z <= 1 << (final.bit_length() + 50)
            actual = 0
            for _ in range(e):
                actual += z % 2
                z = step(z)
            assert z == final and actual == odd
            rows.add(odd % k)
        assert rows == {
            v
            for v in range(k)
            if (b - 30) * k <= (v * k - b * (e % k)) % (k * k) < b * k
        }
        assert len(rows) == 30
        columns += 1
    print(
        "Replayed",
        examples,
        "terminating suffixes and all rows of",
        columns,
        "columns.",
    )


def parameters():
    # Bound alpha and the two speed thresholds with integer powers.
    lo, hi = 1_584_962, 1_584_963
    assert (1 << lo) < 3**1_000_000 < (1 << hi)
    for a in (F(lo, 10**6), F(hi, 10**6)):
        c = 2 / (2 - a)
        assert F("4.8188") < c < F("4.8189")
        assert F(".028424") < 1 / (40 - c) < F(".028425")
        assert F(".065871") < 1 / (20 - c) < F(".065872")
        assert F(1, 800) / (2 - a) > F(".0030117")
        assert F(19, 10) - a > a * F(3, 19)
        assert F(".61831") < F(".98") / a < F(".61832")
    # h is decreasing on [1/2,1]. Compare 2^(100000 h) at both endpoints.
    scale = 100_000**100_000
    assert (61831**61831 * 38169**38169 << 95923) > scale
    assert (61832**61832 * 38168**38168 << 95921) < scale
    # rho=(1+sqrt(3))/(2sqrt(2)) < 49/50
    assert (8 * F(49, 50) ** 2 - 4) ** 2 > 12
    print("Checked clock, speed, area, transfer and contraction inequalities.")


def triangle():
    for m in (8, 14, 32, 64, 100):
        for i in range(2 * m):
            for j in range(i // 4 + 1):
                if (1 << i) * 16 > (1 << m) * 3**j:
                    continue
                for target in (5, 10):
                    z, e = target, 0
                    for _ in range(j):
                        d = next(d for d in range(1, 5) if (z << d) % 9 in (4, 7))
                        z = ((z << d) - 1) // 3
                        e += d
                    z <<= i - e
                    assert 1 < z <= (1 << m)
                    odds = 0
                    for _ in range(i + j):
                        assert z > 1
                        odds += z % 2
                        z = 3 * z + 1 if z % 2 else z // 2
                    assert odds == j and z == target
    print("Replayed both terminating witnesses throughout five triangles.")


def first_passage():
    # Exact fair-bit probabilities under the shortcut parity bijection.
    length = 14
    words = set()
    counts = {s: 0 for s in (3, 5, 8)}
    for residue in range(1 << length):
        x = (1 << length) + residue
        word = 0
        power = 1
        hit_low = set()
        recovered = set()
        for j in range(1, length + 1):
            word = 2 * word + x % 2
            if x % 2:
                power *= 3
            x = step(x)
            for s in counts:
                if (power << s) < (1 << j):
                    hit_low.add(s)
                if s in hit_low and (power << 1) >= (1 << j):
                    recovered.add(s)
        words.add(word)
        for s in recovered:
            counts[s] += 1
    assert len(words) == (1 << length)
    for s, number in counts.items():
        assert number <= 1 << (length + 1 - s)
    assert sum(counts.values()) > 0
    print("Checked every length-14 parity word and three recovery thresholds.")


def padding():
    # Literal all-odd prefixes exercise the shift formula. They are algebraic
    # witnesses only and are outside the size range of the finite census.
    table_scales = table("island_scales")
    tested = 0
    for w in range(460, 901):
        e = w
        n = (1 << w) - 1
        # ceil((w+15)*log2(3)-e) without floating-point rounding.
        d = (3 ** (w + 15)).bit_length() - e
        assert d > 0
        y = n << d
        seen = set()
        odd = 0
        for i in range(e + d):
            assert y > 1 and y not in seen
            seen.add(y)
            if y % 2:
                odd += 1
                y = 3 * y + 1
                assert y not in seen
                seen.add(y)
            y //= 2
        assert y == 3**w - 1 and odd == w and y not in seen
        for k, b, *_ in table_scales:
            if k <= e + d < 2 * k:
                assert -30 * k <= k * w - b * (e + d) < 0
                value = (k * (w % k) - b * ((e + d) % k)) % (k * k)
                assert (b - 30) * k <= value < b * k
                tested += 1
    assert tested == 17133
    print("Replayed", tested, "rounded strip tests on 441 padded prefixes.")


def coalescence():
    # Check the symmetric affine coordinates against actual shifted pairs.
    pairs = 0
    for offset in (-9, -4, 1, 2, 11, 35):
        for x0 in range(1024, 2048):
            x, y = x0, x0 + offset
            level, intercept = 0, F(offset)
            for _ in range(10):
                a = F(3) ** level
                assert y == a * x + intercept
                b = intercept / min(1, a)
                assert b.denominator == 1
                u, v = x % 2, y % 2
                assert v == (u + int(b)) % 2
                new_a = F(3) ** (level + v - u)
                new_b = (3**v * intercept + v - new_a * u) / 2
                mul = F(3**v, 2) * max(1, a) / max(1, new_a)
                assert mul == F(
                    3 ** (u if level > 0 else v if level < 0 else min(u, v)), 2
                )
                assert abs((v - new_a * u) / max(1, new_a)) <= 1
                level, intercept = level + v - u, new_b
                x, y = step(x), step(y)
            pairs += 1
    print("Checked the coalescence recursion on", pairs, "pairs.")


def densities(q):
    # Exact period summation for the stationary finite ternary densities.
    out = [F(1)]
    for r in range(1, q + 1):
        mod, period = 3**r, 2 * 3 ** (r - 1)
        new = [F(0)] * mod
        for y in range(mod):
            for a in range(1, period + 1):
                if (pow(2, a, mod) * y - 1) % 3:
                    continue
                z = (pow(2, a, mod) * y - 1) // 3 % (mod // 3)
                new[y] += 3 * out[z] * F(2 ** (period - a), 2**period - 1)
        assert sum(new) == mod
        assert all(sum(new[i :: mod // 3]) == 3 * x for i, x in enumerate(out))
        out = new
    return out


def inverse():
    rho = densities(2)
    checked = 0
    for length in range(1, 4):
        modulus = 3 ** (length + 2)
        for word in product(range(1, 5), repeat=length):
            w = F(3**length, 2 ** sum(word))
            # Average over odd representatives of every residue.
            mass = F(0)
            for endpoint in range(1, 2 * modulus, 2):
                x = endpoint
                for a in word:
                    p = (x << a) - 1
                    if p % 3:
                        break
                    x = p // 3
                else:
                    assert x > 0 and x % 2
                    mass += w * rho[x % 9]
                    y = x
                    for a in reversed(word):
                        assert (3 * y + 1) % 2 ** (a + 1) == 2**a
                        y = (3 * y + 1) >> a
                    assert y == endpoint
                    checked += 1
            assert mass / modulus == F(1, 2 ** sum(word))
    # First-crossing overshoot reduction, deliberately allowing large overshoots.
    reductions = 0
    for seed in (5, 11, 17, 25):
        for r in range(1, 8):
            for a in range(1, 20):
                if 2**a < 3 * 2**r or (2**a * seed - 1) % 3:
                    continue
                j = 0
                while 2 ** (a - 2 * j) >= 4 * 3 * 2**r:
                    j += 1
                x = (2**a * seed - 1) // 3
                z = (2 ** (a - 2 * j) * seed - 1) // 3
                assert x == 4**j * z + (4**j - 1) // 3 and z % 2
                assert 3 * 2**r <= 2 ** (a - 2 * j) < 4 * 3 * 2**r
                reductions += 1
    print("Checked", checked, "inverse lifts and", reductions, "overshoot reductions.")


if __name__ == "__main__":
    census()
    covers()
    suffixes()
    parameters()
    triangle()
    first_passage()
    padding()
    coalescence()
    inverse()
