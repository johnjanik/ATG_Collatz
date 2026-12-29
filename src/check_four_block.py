"""Verify the four-block exponent and test the residue identities independently.

Use --binary to recompute the rounded binary primitive sum. The large ternary
replay is a separate Make target. All inequalities here use rational arithmetic.
"""

import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import comb

from carry_pressure import SCALE, primitive, weights
from check_carries import fourth_root_upper
from check_increments import DATA, direct_convolution, read
from check_links import ternary_rate
from check_shared import PL, PU, entropy, kl, logs
from four_block import future_threshold, reference, threshold
from link_ternary import TILT

LAM, TAU = F(".6309297"), F(1295, 2048)
C2, C3, OLD = F(".000005324"), F(".001238"), F(".001409223")
Q = 1 - TAU
R = Q**2
CUBIC = F(5, 8)
RHO = 1 - 4 * (1 - CUBIC) * R * (1 + R**2) / (1 + R) ** 4


def rates(binary):
    # On [0,1] the minimum of the quadratic is at the clipped vertex.
    for a, b in [(Q, 1), (1, Q)]:
        u = CUBIC * 4 * a**2 * b**2
        v = a**2 * b**2 + a**3 * b + 2 * a * b**3
        w = CUBIC * (a**4 + b**4) - a**3 * b
        z = min(F(1), v / (2 * u))
        minimum = u * z**2 - v * z + w
        if a == Q:
            assert z == 1 and minimum > F(".004439")
        else:
            assert F(".89102") < z < F(".89103") and minimum > F(".000426")
    assert RHO < F(".876") and TAU == TILT
    ternary_rate(False)  # Check the phase seeds, rounding and small depths.
    d3 = list(read("link_ternary"))[-1][-1]
    assert d3 == 331809851345108431085018990726954
    upper = (fourth_root_upper(F(d3, 2**118)) + F(1002, 10**11)) ** 4
    for factor, zeta, rate in [
        (F(".876"), F("1.0008584"), C3),
        (1, F("1.000977275668"), OLD),
    ]:
        assert factor * upper < (zeta - 1) * zeta**22
        assert logs(zeta)[1] < rate

    w = weights(23, LAM)
    assert SCALE == 2**17 and 2**22 < 54**4 and max(w) < 998244353
    assert sum(comb(23, i) * v**2 for i, v in enumerate(w)) < 998244353 * 3221225473
    d2 = F(309532693983986541194675551226539751, 2**136)
    if binary:
        assert primitive(23, LAM) == d2
        print("Recomputed the binary primitive sum at depth 23.")
    assert logs(1 + (fourth_root_upper(d2) + F(54, SCALE)) ** 4)[1] < C2


def exponents():
    lo, alpha = logs(3)
    assert F(1, 2) < LAM < PL < 1 / alpha < 1 / lo < PU < TAU
    # d + kappa_lambda is cross entropy. The separate upper bounds below
    # also allow a lower check of the old exponent before decimal rounding.
    cost = entropy(PL, 0) + max(kl(x, LAM) for x in (PL, PU))
    assert max(entropy(F(".67"), 0), entropy(F(".73"), 0) + F(".67") * alpha - 1) < F(
        ".91492638"
    )
    assert 2 * (1 - entropy(2 * PL - F(".7"), 0)) > F(".02213914")
    assert 2 * (1 - entropy(2 * PU - F(".7"), 1)) < F(".02213915")
    slope = 4 * (logs(TAU / Q)[0] - logs(LAM / (1 - LAM))[1])
    for rate, simple, combined in [
        (OLD, ".93350280", ".93349814"),
        (C3, ".93347579", ".93347167"),
    ]:
        # Bounds on C use monotonicity of KL on each side of its minimum.
        lower = PL * rate + 4 * (kl(PU, TAU, 0) - kl(PU, LAM))
        upper = PU * rate + 4 * (kl(PL, TAU) - kl(PL, LAM, 0))
        g = slope - rate
        assert g > 0 and upper >= lower > C2
        # Increasing in C and alpha and decreasing in g.
        sp = (alpha * upper + g * C2) / (alpha + g)

        def gamma(x):
            return (4 * cost - 1 + (3 * x + C2) / 4) / 3

        assert gamma(upper) < F(simple) and gamma(sp) < F(combined)
        if rate == OLD:
            assert (4 * entropy(PU, 1) - 1 + (3 * lower + C2) / 4) / 3 > F(".93350278")
        else:
            assert upper < F(".000805212") and g > F(".03334883")
            assert sp < F(".000788729")
        print(
            f"c3={float(rate):.9f}, C~{float(upper):.12f}, g~{float(g):.12f}, "
            f"sparse~{float(sp):.12f}, exponent~{float(gamma(sp)):.12f}"
        )
    assert F(".93350281") - F(".933472") == F(".00003081")


def gap_law(previous):
    """A common numerator vector for X obtained by summing a full gap period."""
    n = len(previous) * 3
    period = 2 * n // 3
    nums = [0] * n
    for i in range(1, period + 1):
        weight = 753 ** (i - 1) * 2048 ** (period - i)
        unit = pow(2, -i, n)
        for x, value in enumerate(previous):
            nums[unit * (1 + 3 * x) % n] += weight * value
    assert sum(nums) * 1295 == sum(previous) * (2048**period - 753**period)
    return nums


def push(nums, inverse=False):
    n = len(nums)
    # Pushforward by R(x)=(x-1)/4. Read the input at the inverse image.
    if inverse:
        return [nums[(x - 1) * pow(4, -1, n) % n] for x in range(n)]
    return [nums[(4 * x + 1) % n] for x in range(n)]


def mix(nums):
    n = len(nums)
    assert pow(4, n, 3 * n) == 1
    total = [0] * n
    a, b = R.numerator, R.denominator
    for j in range(n):
        term = a**j * b ** (n - 1 - j)
        total = [x + term * y for x, y in zip(total, nums)]
        nums = push(nums)
    assert sum(total) * (b - a) == sum(nums) * (b**n - a**n)
    return total


def fourth(x, y=None):
    """Return full and primitive sums of |f|^2 f conjugate(g) by convolution."""
    n = len(x)
    uv = direct_convolution(x, x)
    if y is None:
        y, wz = x, uv
    else:
        wz = direct_convolution(x, y)

    def dot(a, b):
        return F(len(a) * sum(u * v for u, v in zip(a, b)), sum(a) * sum(b))

    def fold(vec):
        return [sum(vec[j :: n // 3]) for j in range(n // 3)]

    total = dot(uv, wz)
    return total, total - dot(fold(uv), fold(wz))


def check_gaps():
    x, z = [1], [1]
    full, mixed = [F(1)], [0]
    for depth in range(1, 6):
        x = gap_law(x)
        # Independent reconstruction from the two possible first trits and Z.
        n = len(x)
        trial = [0] * n
        for e, weight in [(1, 2048), (2, 753)]:
            for j, value in enumerate(z):
                trial[pow(2, -e, n) * (1 + 3 * j) % n] += weight * value
        sx, sy = sum(x), sum(trial)
        assert all(a * sy == b * sx for a, b in zip(x, trial))
        z = mix(x)
        a, d = fourth(x)
        _, e = fourth(z)
        assert d == a - full[-1] > 0
        if depth >= 2:
            for direction in [False, True]:
                assert abs(fourth(x, push(x, direction))[1]) <= CUBIC * d
            assert e <= RHO * d
        for s in range(1, depth):
            assert d <= full[s] * mixed[depth - s]
        full.append(a)
        mixed.append(e)
        print(f"depth {depth}: exact E/D = {float(e / d):.8f} (display rounded)")


def convolution_count(row, mod=None):
    sums = Counter()
    for x, cx in row.items():
        for y, cy in row.items():
            sums[x + y if mod is None else (x + y) % mod] += cx * cy
    return sum(v * v for v in sums.values())


def link_and_weight(word, length):
    c, w = 0, 0
    for j in range(length):
        if word >> j & 1:
            w += 1
            c = 3 * c + 2**j
    return c, w


def check_split():
    # For fixed weights each binary word has equal mass. Check both
    # congruence relaxations before changing the suffix measure.
    total = 0
    for b in range(1, 11):
        classes = defaultdict(Counter)
        all_words = defaultdict(Counter)
        for i in range(b + 1):
            for word in range(2**i):
                c, w = link_and_weight(word, i)
                all_words[i, w][c] += 1
                if i != b:
                    continue

                def size(j, word=word):
                    return 2**j * 3 ** ((word >> j).bit_count())

                t = max(range(b + 1), key=size)
                a = (word >> t).bit_count()
                assert size(t) >= 2**b and 3 * c <= b * size(t)
                p = link_and_weight(word % 2**t, t)[0]
                s = link_and_weight(word >> t, b - t)[0]
                assert c == 3**a * p + 2**t * s
                classes[w, t, a][c] += 1
        for (w, t, a), row in classes.items():
            exact = convolution_count(row)
            assert exact <= convolution_count(all_words[b, w], 2**b)
            assert exact <= (
                convolution_count(all_words[t, w - a], 2**t)
                * convolution_count(all_words[b - t, a], 3**a)
            )
            total += 1
    print(f"Checked both link counts in {total} classes through length 10.")


def check_shells():
    grouped = defaultdict(dict)
    with (DATA / "four_block_groups.csv").open() as stream:
        for row in csv.DictReader(stream):
            m, r = int(row["m"]), int(row["W2m"])
            assert r not in grouped[m]
            assert (row["low_or_high"] == "low") == (5 * r < 7 * m)
            grouped[m][r] = tuple(int(row[k]) for k in ("H2", "H3", "H4", "heavy"))
    with (DATA / "four_block_shells.csv").open() as stream:
        table = list(csv.DictReader(stream))
    assert [int(row["m"]) for row in table] == sorted(grouped) == list(range(8, 35))
    for row in table:
        m = int(row["m"])
        rows = grouped[m]
        low = [c for k, c in rows.items() if 5 * k < 7 * m]
        cut = future_threshold(m)
        assert int(row["future_threshold"]) == cut
        assert 3 ** (5 * cut + 7 * m - 5) < 2 ** (20 * m) < 3 ** (5 * cut + 7 * m)
        assert all(r >= threshold(2 * m) for r in rows)
        assert all(c[2] <= c[3] for c in low)
        for keys, population in [
            (("H2", "H3", "H4"), rows.values()),
            (("low2", None, "low4", "low_heavy"), low),
        ]:
            for i, key in enumerate(keys):
                if key:
                    assert int(row[key]) == sum(c[i] for c in population)
        if m <= 15:
            assert reference(m) == {0: (int(row["H1"]), 0, 0, 0), **rows}
    assert tuple(
        map(int, (table[-1][k] for k in ("low2", "low_heavy", "low4", "H4")))
    ) == (19003889, 2608705, 456299, 839491)
    check_steps(table)
    print(
        "All 27 shell totals agree with their groups. Direct scans agree through m=15."
    )


def direct_steps(m):
    """Compute the forecast changes start by start from the integer quotient."""
    rows = [[0, 0] for _ in range(2 * m)]
    cut = future_threshold(m)
    for n in range(2**m, 2 ** (m + 1)):
        c, w, x = 0, 0, n
        for t in range(2 * m):
            if x & 1:
                w += 1
                c = 3 * c + 2**t
                x = 3 * x + 1
            x //= 2
            if 3**w < 2 ** (t + 1):
                break
        else:
            if 5 * w >= 7 * m:
                continue
            assert divmod(3**w * n + c, 2 ** (2 * m)) == (x, 0)
            a = 0
            for j in range(2 * m):
                bit = x & 1
                rows[j][0] += bit
                if 0 <= cut - 1 - a < 2 * m - j:
                    rows[j][1] += (2 * bit - 1) * comb(2 * m - j - 1, cut - 1 - a)
                a += bit
                x = (3 * x + 1) // 2 if bit else x // 2
    return rows


def example():
    x, w, c, first_drop = 795, 0, 0, None
    for j in range(36):
        if x % 2:
            w += 1
            c = 3 * c + 2**j
            x = 3 * x + 1
        x //= 2
        if first_drop is None and 3**w < 2 ** (j + 1):
            first_drop = j + 1
        if j == 17:
            assert (w, c, x) == (12, 866965, 1615)
            assert 3**w * 795 + c == 2**18 * x
    assert (first_drop, w - 12, future_threshold(9)) == (27, 13, 11)
    assert [pow(2, -i, 9) * 4 % 9 for i in (1, 3)] == [2, 5]


def check_steps(table):
    # Compare rounded log claims via intervals for the exact products.
    displayed = {
        20: (-23506, 103576),
        24: (32328, 48343),
        28: (2337, 13897),
        30: (2071, 7735),
        32: (3490, 5424),
        34: (-2342, 1847),
    }
    rows = defaultdict(list)
    for m, j, eligible, ones, score, delta in read("four_block_steps"):
        assert j == len(rows[m])
        rows[m].append((eligible, ones, score, delta))
    assert sorted(rows) == list(range(8, 35))
    assert F(".01") + F(".995") * F(".012") == F(".02194") < F(".02213914")
    for shell in table:
        m, count, target = (int(shell[k]) for k in ("m", "low2", "low_heavy"))
        assert len(rows[m]) == 2 * m
        if m <= 15:
            assert direct_steps(m) == [[y, d] for n, y, s, d in rows[m]]
        first = count * sum(
            comb(2 * m, k) for k in range(future_threshold(m), 2 * m + 1)
        )
        expected = first
        positive = F(1)
        for n, ones, score, delta in rows[m]:
            assert n == count and 0 <= ones <= n
            assert score == expected and abs(delta) <= score
            assert (score + delta) % 2 == 0
            expected = (score + delta) // 2
            if delta > 0:
                positive *= F(score + delta, score)
        assert expected == target
        if m in displayed:
            for value, rounded in zip(
                (F(target * 2 ** (2 * m), first), positive), displayed[m]
            ):
                low, high = logs(value)
                assert (
                    rounded - F(1, 2) < 10**6 * low <= 10**6 * high < rounded + F(1, 2)
                )
    assert sum(d > 0 for n, y, s, d in rows[34]) == 28
    n, y, score, d = rows[34][13]
    assert 2 * y - n == 1151 and d < 0
    assert all((s + d) ** 200 < 2 * s**200 for n, y, s, d in rows[34])
    print("All 1,134 forecast increments telescope. The six displayed log pairs agree.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--binary", action="store_true")
    rates(cli.parse_args().binary)
    exponents()
    example()
    check_gaps()
    check_split()
    check_shells()
