"""Check the continuation estimates by rational intervals and exact enumeration."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, prod

from check_increments import DATA
from check_shared import PL, PU, entropy, logs
from four_block import future_threshold


def constants():
    a, A = logs(3)
    assert PL < 1 / A < 1 / a < PU
    theta = 2 * PL - F(".7")
    assert theta > F(".54") and 2 * (1 - entropy(theta, 0)) > F(".02213914")
    sigma = entropy(2 * PU - F(".5"), 1)
    assert sigma > F(".79193428") and entropy(2 * PL - F(".5"), 0) < F(".79193429")
    # Minimum prefix surplus and the minimum slope before a good block.
    excess = 2 * PL - 1 - F(".0004")
    assert a * (excess + F(".45")) - F(".9") > F(".22")
    assert a * (excess + F(".325")) - (1 - F(".46") * a) * F("3.35") > F(".021")
    assert a * (excess + F(".325") + F(".04545")) - (1 - a / 2) * F("1.26") > F(".7")
    assert F("1.1") / 14 * (1 - entropy(F(".54"), 0)) > 34 * F(".00001")
    assert F(".09") * (1 - entropy(F(".505"), 1)) < F(".0000065")
    assert F(".00001") - F(".0000065") == F(".0000035")
    assert 1 + F(".30") + F(".00045") < F("1.4")
    family = F(".1") + F(".9") * entropy(F(".712") / F(".9"), 1) - F(".0000065")
    assert 2 * PU - 1 - F(".0004") < F(".712") - F(".45") < F(".30")
    assert family > F(".7654")
    upper = F(".1") + F(".9") * entropy(F(".5") + excess / F(".9"), 0)
    assert upper < F(".76646") and sigma - upper > F(".02547")

    # A prescribed genuine past suffix of length .12m, with the earlier
    # link relaxed. The .8m future prefix still leaves .08m free digits.
    assert F(".08") + F(".8") * entropy(F(".675"), 1) > F(".8077")
    assert F("1.14") * a - F("1.2") > F(".60")
    assert F("1.135") * a - 2 > -F(".21")
    assert F("1.135") > 2 * (2 * PU - F(".7"))

    # At a deep dip before m future bits, u=1 and Delta=0 maximize
    # the entropy upper bound. For a later dip use the zero budget.
    drop = F(".74")
    x = (1 - drop) / a
    y = (2 - 2 * theta - drop) / (a - 1)
    assert 0 < x < y < F(".233")
    assert PL * logs((1 - x) / x)[0] > 1 and logs((1 - y) / y)[0] > A - 1
    assert entropy(x, 0) < F(".644") and entropy(y, 0) < F(".78316")
    assert sigma - F(".78316") > F(".00877")
    # Uniform forecasts: either a dip has already occurred, or the observed
    # prefix has to be compatible with a later dip at a specified horizon.
    early = F(".1176")
    assert F(".61") * PU - 2 * early < F(".15")
    assert PL * logs(F(".85") / F(".15"))[0] > 1
    assert entropy(F(".15"), 0) < F(".61")
    gap1 = 2 * theta - 1 - early
    gap2 = F(".675") + 2 * theta - 1 - F("1.26") * PU
    assert gap1 > F(".0061") and gap2 > F(".0037")
    # log2(e)>1.44, since the partial sum of exp(1) through 1/6! is 1957/720.
    assert logs(F(1957, 720))[0] > F("1.44")
    assert F("1.44") * F(".0061") ** 2 > F(".000051")
    assert F("1.44") * 2 * F(".0037") ** 2 / F(".65") > F(".000051")
    assert drop * F(".933472") == F(".69076928")
    print(
        "Denominator exponent >",
        float(sigma),
        "deep heavy exponent <",
        float(entropy(y, 0)),
    )
    # Agreement weights and their dual. All displayed strict margins are
    # checked on the outward side of the rational log intervals.
    t, z = F(1, 40), F(3, 1000)
    g = 2 * (
        2 * (theta * logs(1 + z)[0] + (1 - theta) * logs(1 - z)[0])
        - logs(1 + z * z / t)[1]
    )
    assert g > F(".00107734")
    assert 2 * logs(1 + F(".01493") * t)[1] < g
    assert (F(".01493") - F(".01")) / F(".99") > F(".0049")
    assert 2 * logs(1 + F(".0135") * t)[1] < F(".000975")
    assert 2 * logs(1 + t)[1] < F(".071248")
    assert drop * F(".933472") + F(".071248") < sigma - F(".0299")
    limit = F("1.4") * A - 1
    close = limit * entropy(F(".17") / limit, 0)
    assert close < F(".710446") and close + F(".071248") < sigma - F(".0102")
    low = F(".513")
    assert 2 * (low * logs(1 + t)[1] + (1 - low) * logs(1 - t)[1]) < F(".000974")
    assert logs(1 + t * t)[1] < F(".000902")
    assert (g - F(".000975")) / 2 > F(".000051")
    print("Dual gain >", float(g), "near-perfect count exponent <", float(close))


def walk(x, k):
    bits = 0
    for i in range(k):
        bits |= (x % 2) << i
        x = (3 * x + 1) // 2 if x % 2 else x // 2
    return x, bits


def test_lifts():
    # Check the common completion identity for all shifted prefixes of all
    # signed cuts on small genuine shells, using direct integer arithmetic.
    checked = 0
    for m in range(3, 8):
        length = 2 * m
        k = future_threshold(m)
        for n in range(2**m, 2 ** (m + 1)):
            y, word = walk(n, length)
            r = word.bit_count()
            if 5 * r >= 7 * m or any(
                3 ** (word % (2**i)).bit_count() < 2**i for i in range(1, length + 1)
            ):
                continue
            for v in (0, 3):
                y0, first = walk(n + (v << (2 * m)), length)
                assert first == word and y0 == y + 3**r * v
                for j in range(length + 1):
                    point, pref = walk(y0, j)
                    a = pref.bit_count()
                    # For n+2^(2m)*(v+2^j h), the prefix is unchanged.
                    words = []
                    for h in range(2 ** (length - j)):
                        shifted = n + ((v + (h << j)) << length)
                        x, u = walk(shifted, length + j)
                        assert x == point + 3 ** (r + a) * h and u == word + (
                            pref << length
                        )
                        words.append(walk(x, length - j)[1])
                    assert len(set(words)) == 2 ** (length - j)
                    assert sum(a + w.bit_count() >= k for w in words) == sum(
                        comb(length - j, i)
                        for i in range(max(0, k - a), length - j + 1)
                    )
                    checked += 1
    assert checked > 0
    print("Checked", checked, "complete shift identities at integer quotients.")


def direct(m):
    # Enumerate every start independently of the binary lifting program.
    k = future_threshold(m)
    kept, late = [], []
    steps = 27 * m // 20
    heavy = deep_hits = deep = n = 0
    for start in range(2**m, 2 ** (m + 1)):
        x = start
        w = c = 0
        for j in range(2 * m):
            if x % 2:
                x = 3 * x + 1
                c = 3 * c + 2**j
                w += 1
            x //= 2
            if 3**w < 2 ** (j + 1):
                break
        else:
            if 5 * w >= 7 * m:
                continue
            n += 1
            assert divmod(3**w * start + c, 2 ** (2 * m)) == (x, 0)
            y = x
            future = []
            dip = False
            ok_at_cut = False
            a = 0
            for j in range(2 * m):
                d = x % 2
                future.append(d)
                a += d
                x = (3 * x + 1) // 2 if d else x // 2
                if 3 ** (50 * (w + a)) < 2 ** (50 * (2 * m + j + 1) - 37 * m):
                    dip = True
                if j + 1 == steps:
                    ok_at_cut, at_cut = not dip, x
            heavy += a >= k
            if dip:
                if ok_at_cut:
                    late.append((y, at_cut, future[:steps]))
                deep += 1
                deep_hits += a >= k
            else:
                kept.append((y, x, future))
    return (
        (n, heavy, deep, deep_hits, len(late)),
        histogram(m, kept),
        histogram(m, late),
    )


def histogram(m, kept):
    counts = Counter()
    for u, x, s in kept:
        for v, y, t in kept:
            agree = sum(a == b for a, b in zip(s, t))
            counts[agree, int(x == y)] += 1
            if x != y and m <= 13:
                assert runs(u, v, len(s)) == agree
    return counts


def runs(x, y, left):
    # Equal parities divide the difference by 2 up to an odd multiplier.
    matches = 0
    while left:
        u = abs(x - y)
        assert u
        k = min((u & -u).bit_length() - 1, left)
        matches += k
        x = walk(x, k)[0]
        y = walk(y, k)[0]
        left -= k
        if left:
            if x % 2 == 0:
                x, y = y, x
            assert x % 2 == 1 and y % 2 == 0
            x, y = (3 * x + 1) // 2, y // 2
            left -= 1
    return matches


def stress_check():
    # Exact CRT intersections from Proposition 14. Check the past segment,
    # the real tolerance and both lifts for several successive progressions.
    # We make no assertion here that the earlier past is admissible.
    from four_block import threshold

    tested = 0
    for m in (40, 64, 80, 128, 200):
        q = 2**m
        b = 3 * m // 25
        a = threshold(b) - 1
        r = threshold(2 * m)
        t = 4 * m // 5
        u = (27 * m + 49) // 50
        offset = 3**a - 2**a
        residue = offset * pow(2**b, -1, 3**a) % 3**a
        for shift in (0, 1, 2):
            # Place the last one at three nearby positions.
            word = ((1 << (u - 1)) - 1) | (1 << (u - 1 + shift))
            assert word.bit_count() == u
            assert all(
                3 ** (word % (2**i)).bit_count() >= 2**i for i in range(1, t + 1)
            )
            x = 0
            for i in range(t):
                if walk(x, i)[0] % 2 != (word >> i) & 1:
                    x += 2**i
            step = 2**t * 3**a
            first = x + 2**t * ((residue - x) * pow(2**t, -1, 3**a) % 3**a)
            lo = (11 * 3**r + 10 * q - 1) // (10 * q)
            y = lo + (first - lo) % step
            assert 10 * q * (y + step) < 19 * 3**r
            for start in (y, y + step):
                prev, rem = divmod((start << b) - offset, 3**a)
                assert rem == 0 and walk(prev, b) == (start, 2**a - 1)
                value = F(prev << (2 * m - b), 3 ** (r - a))
                n = (int(value) - 2) // 2 * 2 + 1
                assert q <= n < 2 * q and 1 <= value - n < 3
                assert walk(start, t)[1] == word
            assert walk(y + step, t)[0] - walk(y, t)[0] == 3 ** (a + u)
            tested += 1
    print("Verified", tested, "exact suffix and continuation progressions.")


def spectral_check():
    # Check the dual and the tilted pair recurrence on every nonempty
    # subset of the three-bit cube, then test a population with repetitions.
    t, z = F(1, 40), F(3, 1000)
    cube = list(product((-1, 1), repeat=3))
    for mask in range(1, 2**8 + 1):
        rows = [x for j, x in enumerate(cube) if mask >> j & 1] or cube + cube[2:5]
        n = len(rows)
        pair = {(i, j): F(1, n * n) for i in range(n) for j in range(n)}
        for k in range(3):
            before = sum(pair.values())
            bias = sum(v * rows[i][k] * rows[j][k] for (i, j), v in pair.items())
            assert bias >= 0
            pair = {
                (i, j): v * (1 + t * rows[i][k] * rows[j][k])
                for (i, j), v in pair.items()
            }
            assert sum(pair.values()) == before + t * bias
        walsh = sum(
            t ** sum(flags)
            * F(sum(prod(x for x, f in zip(row, flags) if f) for row in rows), n) ** 2
            for flags in product((0, 1), repeat=3)
        )
        assert sum(pair.values()) == walsh
        tilted = sum(prod(1 + z * x for x in row) for row in rows) / n
        assert tilted**2 <= walsh * (1 + z * z / t) ** 3
    print("Walsh identities and the pair bias verified on 256 small populations.")


def table(name):
    with (DATA / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def half_rate(n, length, j, x):
    return (
        x**2 * 2**length * j**j * (length - j) ** (length - j) <= n**4 * length**length
    )


def check_tables():
    pairs = defaultdict(dict)
    for row in table("continuation_pairs"):
        m, j, x, y = map(int, row.values())
        assert j == len(pairs[m]) and x % 2 == 0
        pairs[m][j] = x, y
    shorter = defaultdict(dict)
    for row in table("continuation_late"):
        m, j, a, x, y = map(int, row.values())
        assert j == 27 * m // 20 and a == len(shorter[m]) and x % 2 == 0
        shorter[m][a] = x, y
    assert sorted(shorter) == sorted(pairs)
    totals = table("continuation_totals")
    assert [int(row["m"]) for row in totals] == list(range(8, 29)) == sorted(pairs)
    original = {int(r["m"]): r for r in table("four_block_shells")}
    tested = short_tests = 0
    for row in totals:
        (m, n, b, d, bd, size, square, merged, near) = map(int, list(row.values())[:9])
        assert n == int(original[m]["low2"]) and b == int(original[m]["low_heavy"])
        assert size == n - d and bd == 0 and size**2 == square
        late = int(row["late"])
        assert 0 <= late <= d
        if m <= 15:
            counts, hist, short_hist = direct(m)
            assert counts == (n, b, d, bd, late)
            assert all(
                values == (short_hist[j, 0], short_hist[j, 1])
                for j, values in shorter[m].items()
            )
            assert all(
                values == (hist[j, 0], hist[j, 1]) for j, values in pairs[m].items()
            )
        steps = 27 * m // 20
        assert len(shorter[m]) == steps + 1
        assert sum(x + y for x, y in shorter[m].values()) == late**2
        short_mid = 0
        for j, (x, y) in shorter[m].items():
            assert 0 <= x and 0 <= y and (j == steps or y % 2 == 0)
            if 513 * steps < 1000 * j < 915 * steps:
                short_mid += 41**j * 39 ** (steps - j) * x
                assert half_rate(n, steps, j, x)
                short_tests += 1
        length = 2 * m
        assert len(pairs[m]) == length + 1
        assert square == sum(x + y for x, y in pairs[m].values())
        assert merged == sum(y for x, y in pairs[m].values())
        assert near == sum(
            x for j, (x, y) in pairs[m].items() if 1000 * j >= 915 * length
        )
        all_mass = mid = 0
        for j, (x, y) in pairs[m].items():
            assert 0 <= x and 0 <= y and (j == length or y % 2 == 0)
            term = 41**j * 39 ** (length - j)
            all_mass += term * (x + y)
            if 513 * length < 1000 * j < 915 * length:
                mid += term * x
                # Exact finite test of P(A=j) <= 2^[-m(1-h(j/L))].
                # Square the inequality to clear the exponent L/2=m.
                assert half_rate(n, length, j, x)
                tested += 1
        assert all_mass >= square * 40**length
        energy = F(all_mass, square * 40**length)
        fair = F(
            sum(comb(length, v) for v in range(future_threshold(m), length + 1)),
            2**length,
        )
        for key, ratio in [
            ("observed_rate", F(b, n)),
            ("fair_rate", fair),
            ("energy_per_retained_pair", energy),
            ("middle_per_eligible_pair", F(mid, n * n * 40**length)),
            ("late_middle_per_eligible_pair", F(short_mid, n * n * 40**steps)),
        ]:
            assert abs(F(row[key]) - ratio) < F(51, 10**14)
        if m == 28:
            assert (n, b, size, merged, square) == (
                532610,
                93273,
                518384,
                2835964,
                268721971456,
            )
            assert pairs[m][51] == (8, 196)
            assert (late, steps, sum(y for _, y in shorter[m].values())) == (
                13881,
                37,
                36559,
            )
            assert F("1.00010142") < energy < F("1.00010143")
            assert logs(energy)[1] / m < F(".00000523")
    assert (tested, short_tests) == (303, 201)
    print(
        "Recounted every pair through m=15.",
        tested,
        "full and",
        short_tests,
        "shorter inequalities passed through m=28.",
    )


if __name__ == "__main__":
    constants()
    test_lifts()
    stress_check()
    spectral_check()
    check_tables()
