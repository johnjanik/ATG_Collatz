"""Check the five-block estimate, primitive Fourier bounds and quotient identities."""

import csv
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import prod
from pathlib import Path
from random import Random

from check_overlap import log2_interval
from check_sieve import viable
from primitive_moments import SCALE, TILTS, convolution
from rotation_counts import LENGTHS, TERNARY_LENGTHS, short_residues, strip

DATA = Path(__file__).resolve().parents[1] / "data"


def read(name):
    with (DATA / (name + ".csv")).open() as stream:
        reader = csv.reader(stream)
        next(reader)
        for row in reader:
            yield tuple(map(int, row))


def direct_convolution(f, g):
    n = len(f)
    return [sum(y * g[(i - j) % n] for j, y in enumerate(f)) for i in range(n)]


def exact_moments(tilt, q, depth):
    # Sum the infinite geometric law in residue classes of the gap.
    # Work with a common denominator, without truncation or rounding.
    a, b = tilt.numerator, tilt.denominator
    probabilities = [1]
    denominator = 1
    last = F(1)
    result = []
    for r in range(1, depth + 1):
        n = 3**r
        period = 2 * n // 3
        den = b**period - (b - a) ** period
        masses = [0] * n
        for g in range(1, period + 1):
            value = a * (b - a) ** (g - 1) * b ** (period - g)
            unit = pow(2, -g, n)
            for j, y in enumerate(probabilities):
                masses[unit * (1 + 3 * j) % n] += value * y
        denominator *= den
        assert sum(masses) == denominator
        probabilities = masses
        power = masses
        for _ in range(q // 2 - 1):
            power = direct_convolution(power, masses)
        current = F(n * sum(x * x for x in power), denominator**q)
        result.append(current - last)
        last = current
    return result


def check_primitive():
    bounds = {}
    small = {q: exact_moments(tau, q, 4) for q, tau in TILTS.items()}
    for r, q, p, mass, num, error, den in read("primitive_moments"):
        assert p == 10000 * TILTS[q] and den == SCALE**q
        assert 0 < mass <= SCALE and num >= 0
        assert error == 2 * 3 ** (r - 1) * q * (SCALE - mass) * SCALE ** (q - 1)
        lo, hi = F(num - error, den), F(num + error, den)
        assert (r, q) not in bounds
        bounds[r, q] = lo, hi
        if r <= 4:
            assert lo <= small[q][r - 1] <= hi
    assert len(bounds) == 20
    for q in TILTS:
        for r in range(1, 11):
            for s in range(1, 11 - r):
                # New frequencies at r+s are bounded by the new ones at r
                # multiplied by the complete moment at s.
                assert bounds[r + s, q][1] <= bounds[r, q][0] * (
                    1 + sum(bounds[j, q][0] for j in range(1, s + 1))
                )
    for n in (1, 7, 15, 48):
        a = [(j + 3) ** 5 for j in range(n)]
        b = [(49 - j) ** 3 for j in range(n)]
        for z in (a, b):
            assert convolution(a, z) == direct_convolution(a, z)
    print(
        "Geometric gap sums through four trits, all primitive recurrences and convolution checks passed."
    )
    return bounds


def check_rates(bounds):
    pl, pu = F(".6309297535714"), F(".6309297535715")
    alpha_low, alpha = log2_interval(3)
    assert pl < 1 / alpha < 1 / alpha_low < pu
    upper = F(".636")

    def entropy(v, side):
        return -v * log2_interval(v)[side] - (1 - v) * log2_interval(1 - v)[side]

    dl, du = entropy(pu, 1), entropy(pl, 0)
    assert F(".94995552") < dl < du < F(".94995554")
    umax = alpha * upper - entropy(upper, 1)
    assert umax < F(".062083")
    assert (1 - du) * F("1.25") > F(".0625555")
    assert umax * F("1.25") < F(".077604")
    beta = {4: F(".02734"), 6: F(".00067")}
    for q, c in [(4, F(".042325")), (6, F(".000267"))]:
        lo, hi = bounds[10, q]
        assert log2_interval(1 + hi)[1] < c
        assert hi - lo < 2 * F(".00000000061")
        assert (
            F(".0297715" if q == 4 else ".0001849")
            < lo
            < hi
            < F(".0297716" if q == 4 else ".0001850")
        )
        tau = TILTS[q]
        # Largest slope when sigma=0.636. Largest value at gamma=p when sigma=p.
        assert c + q * log2_interval(upper * (1 - tau) / (tau * (1 - upper)))[1] < 0
        kl = (
            pl * log2_interval(pl / tau)[1]
            + (1 - pl) * log2_interval((1 - pl) / (1 - tau))[1]
        )
        assert pu * c + q * kl < beta[q]
        assert log2_interval(1 + (2 * upper - 1) ** q)[1] < beta[q]
        if q == 6:
            assert upper * c + q * kl < F(".00067")
    rate = F(".00568")
    assert (3 * beta[4] + 13 * beta[6]) / 16 < rate
    assert 2 * rate * umax < F(".000706")
    improved = 8 * (1 - F(5, 4) * (1 - du) + rate / 4)
    assert improved < F("7.51092")
    assert du + improved * (1 - dl) < F("1.325836")
    # The all-start bound uses the same tilt p across all weights <= 0.642.
    low_h = du - (1 - du - beta[6]) / 6
    assert low_h < F(".941727")
    assert entropy(F(".642"), 0) < F(".941011")
    assert F(".642") * alpha < F("1.2")
    price = 31 * low_h + du + (F(31, 475) + F(64, 95)) * du
    assert price < F("30.845443")
    assert F(3, 2) * price < F("46.26817")
    assert F(31) * (-F(1, 6)) - 1 + F(31, 95) + F(64, 95) < 0
    print(
        "Both frequency exponents and the cumulative and terminal bounds passed rational checks."
    )


def floor_sum(n, m, a, b):
    """Sum floor((a*x+b)/m) on [0,n), by transposing the integer points."""
    answer = 0
    while True:
        u, a = divmod(a, m)
        v, b = divmod(b, m)
        answer += u * n * (n - 1) // 2 + v * n
        if a * n + b < m:
            return answer
        n, b = divmod(a * n + b, m)
        a, m = m, a


def check_rotation():
    random = Random(119)
    for _ in range(500):
        n = random.randrange(200)
        mod = random.randint(1, 400)
        a, b = [random.randrange(-600, 600) for _ in range(2)]
        w = random.randint(0, mod)
        want = [x for x in range(n) if (a * x + b) % mod < w]
        assert sorted(short_residues(n, mod, a, b, w)) == want
        assert floor_sum(n, mod, a, b) - floor_sum(n, mod, a, b - w) == len(want)
    tables = defaultdict(list)
    for row in read("rotation_counts"):
        tables[row[:5]].append(row[5:])
    assert len(tables) == 17 and sum(map(len, tables.values())) == 756
    assert {key[0] for key in tables} == set(LENGTHS)
    for (m, k, h, j, b), rows in tables.items():
        d = 3**k
        assert 1 << m <= d and 1000 * k <= 636 * m
        assert d // 3 < 1 << m or k == 636 * m // 1000
        s = k**k * (m - k) ** (m - k)
        assert s << h <= m**m < s << (h + 1)
        v = (d + k * d // (3 << m)) >> h
        assert 1 << j <= v < 2 << j and b == j // 4
        size, step, width = 1 << (5 * b), 1 << (m + h - 5 * b), (d - 1) // v
        _, _, diffs = strip(m, k, h)
        assert len(set(diffs)) == len(diffs)
        assert all(
            0 < x < size and abs((step * x + width) % d - width) <= width for x in diffs
        )
        assert len(diffs) + 1 == floor_sum(size, d, step, width) - floor_sum(
            size, d, step, -width - 1
        )
        expected = []
        for block in range(1, 6):
            mod = 1 << ((6 - block) * b)
            for w in range(min(block * b, k) + 1):
                if 3**w < 1 << (block * b):
                    continue
                count = 0
                for x in diffs:
                    y = x * pow(3**w, -1, mod) % mod
                    if y < mod >> b or mod - y < mod >> b:
                        count += 1
                expected.append((block, w, len(diffs), count))
        assert rows == expected
        if m == 1024:
            assert (len(diffs), max(r[-1] for r in rows)) == {
                647: (5910, 4),
                651: (4670, 8),
            }[k]
    print(
        "All 756 rotation counts passed. Independent floor sums verified each full strip."
    )


def check_ternary():
    observed = list(read("ternary_rotations"))
    expected = []
    for m in TERNARY_LENGTHS:
        b = m // 5
        k = next(w for w in range(1, m + 1) if 3**w >= 1 << m)
        assert 1000 * k <= 642 * m
        for block in range(1, 6):
            for weight in range(1, min(k, block * b) + 1):
                d = 3**weight
                if d < 1 << (block * b):
                    continue
                distance = d >> b
                step = pow(1 << (m + (2 - block) * b), -1, d)
                full = 3**k
                V = (full + k * full // (3 << m)) >> b
                n = 1 + (full - 1) // V
                assert n == 1 + (1 << b)
                count = (
                    floor_sum(n, d, step, distance)
                    - floor_sum(n, d, step, -distance - 1)
                    - 1
                )
                expected.append((m, k, b, block, weight, count))
    assert expected == observed
    print(f"Independent floor sums matched all {len(expected)} ternary rotations.")


def constant(x, length):
    w = c = 0
    for j in range(length):
        if x & 1:
            w += 1
            c = 3 * c + (1 << j)
            x = (3 * x + 1) // 2
        else:
            x //= 2
    return x, w, c


def check_blocks(m, k):
    """Independent forward traces for both block factorizations and the row bound."""
    d = 3**k
    q = 1 << m
    b = m // 5
    B = 1 << b
    V = (d + k * d // (3 * q)) // B
    # Split into five blocks and a possible leftover string. Keep the
    # residues before any Fourier transform, so comparisons are exact.
    blocks = [(j * b, b) for j in range(5)]
    if m % 5:
        blocks.append((5 * b, m % 5))
    for x in range(q):
        t, w, c = constant(x, m)
        if w != k:
            continue
        direct = 0
        inverse = 0
        state = x
        cumulative = 0
        for s, length in blocks:
            state, new_weight, part = constant(state, length)
            cumulative += new_weight
            direct += (part << s) * 3 ** (k - cumulative)
            inverse -= (part << s) * pow(3, -cumulative, q)
        assert state == t and direct == c and inverse % q == x
    counts = [0] * B
    common = [0] * d
    for t, x, c in viable(m, k):
        counts[t % B] += 1
        for v in range(-V, V + 1):
            common[(c - q * B * v) % d] += 1
    assert sum(counts)
    for a in range(d):
        assert common[(q * a) % d] >= counts[a % B]
    # Each admissible continuation in a shift group must come from one of
    # its allowed low classes. Check the Holder inequality before merging.
    allowed = []
    for y in range(B):
        state = y
        total = k
        for j in range(1, b + 1):
            total += state & 1
            state = (3 * state + 1) // 2 if state & 1 else state // 2
            if 3**total < q << j:
                break
        else:
            allowed.append(y)
    assert allowed
    for shift in range(B):
        occupancy = sum(counts[(y - shift) % B] for y in allowed)
        for power in (6, 9):
            assert occupancy**power <= len(allowed) ** (power - 1) * sum(
                x**power for x in counts
            )


def check_quotients(m, k, h, i):
    q, d, H, B = 1 << m, 3**k, 1 << h, 1 << i
    n = ((3 + k) * d // 3).bit_length()
    length = 1 << (n - i)
    V = (d + k * d // (3 * q)) // H
    reps = {}
    for t, x, c in viable(m, k):
        reps.setdefault(t % q, (x, c))
    families = defaultdict(set)
    for x, c in reps.values():
        y, w, p = constant(x, i)
        _, r, s = constant(y, m - i)
        assert w + r == k and c == 3**r * p + B * s
        families[x % B].add(s)
    lookup = defaultdict(set)
    expected = defaultdict(set)
    for v in range(-V, V + 1):
        z, rv = divmod(q * H * v, d)
        for x, c in reps.values():
            a = (c - rv) % B
            expected[a, (c - rv) // B % length].add(v)
        for a in range(B):
            xv = (z - a * pow(d, -1, B)) % B
            if xv not in families:
                continue
            _, w, p = constant(xv, i)
            offset, rem = divmod(3 ** (k - w) * p - rv - a, B)
            assert not rem
            assert (B * offset + q * H * v + a) % 3 ** (k - i) == 0
            for s in families[xv]:
                assert 0 <= s < length
                b = (s + offset) % length
                assert v not in lookup[a, b]
                lookup[a, b].add(v)
    assert lookup == expected
    if m == 8:
        # Compare an elementary symmetric polynomial to all distinct subsets.
        assert 2 * V + 1 == 11
        active = False
        for a in range(B):
            counts = [
                sum(v in lookup.get((a, b), ()) for b in range(length))
                for v in range(-V, V + 1)
            ]
            for b in range(length):
                actual = lookup.get((a, b), ())
                values = [
                    length * (v in actual) - c for v, c in zip(range(-V, V + 1), counts)
                ]
                poly = [1] + [0] * 9
                for y in values:
                    for r in range(9, 0, -1):
                        poly[r] += y * poly[r - 1]
                assert poly[9] == sum(map(prod, combinations(values, 9)))
                active |= bool(poly[9])
        assert active


if __name__ == "__main__":
    check_rates(check_primitive())
    check_rotation()
    check_ternary()
    for m, k in [(10, 7), (11, 7), (12, 8), (13, 9), (14, 9)]:
        check_blocks(m, k)
    print(
        "Both five-block factorizations and all low-shift counts passed at lengths 10 to 14."
    )
    for args in [
        (8, 6, 7, 0),
        (10, 7, 8, 4),
        (12, 8, 11, 6),
        (17, 11, 15, 8),
        (19, 12, 18, 9),
    ]:
        check_quotients(*args)
    print(
        "Five exact suffix reconstructions and a centered ninth-order expansion passed."
    )
