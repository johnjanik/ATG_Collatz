"""Rational certificates and finite checks for the shared digit estimates."""

import csv
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, comb, factorial, floor, isqrt, prod

from centered import CASES as CUTS
from centered import centered, coefficients, update
from check_increments import DATA, direct_convolution, exact_moments, read
from check_overlap import log2_interval
from shared_digits import CASES, fibers, parity, words
from trit_certificate import DEPTH, ERROR, RADIX, TILT, UNIT, seed

PL, PU = F(".6309297535714"), F(".6309297535715")
DL, DU = F(".94995552"), F(".94995554")
SIG = F(".636")
BETA = F(".00353")


def logs(x):
    # Keep the cost of the rational atanh expansion independent of the
    # denominators of the large powers in the array moment.
    x = F(x)
    e = x.numerator.bit_length() - x.denominator.bit_length()
    scale = F(2) ** (64 - e)
    a, b = floor(x * scale), ceil(x * scale)
    return (
        F(floor(10**14 * log2_interval(a / scale)[0]), 10**14),
        F(ceil(10**14 * log2_interval(b / scale)[1]), 10**14),
    )


def entropy(x, i):
    return -x * logs(x)[i] - (1 - x) * logs(1 - x)[i]


def kl(x, q, i=1):
    return x * logs(x / q)[i] + (1 - x) * logs((1 - x) / (1 - q))[i]


def bias(r, tilt):
    a, b = 2 * tilt, 2 - 2 * tilt
    u = (9 + r) // 2
    return (a**u * b ** (9 - u) + b**u * a ** (9 - u)) / 2


def pressure(tilt, order):
    return sum(comb(9, j) * bias(9 - 2 * j, tilt) ** order for j in range(5)) / 256


def schedule():
    with (DATA / "shared_weights.csv").open() as f:
        for j, l, x in list(csv.reader(f))[1:]:
            yield int(j), int(l), F(x)


def check_constants():
    low, alpha = logs(3)
    assert PL < 1 / alpha < 1 / low < PU
    assert DL < entropy(PU, 1) < entropy(PL, 0) < DU
    assert alpha * SIG - entropy(SIG, 1) < F(".062083")
    assert 16 * F(".062083") < 1
    assert F(".062083") * 4 / 3 < F(".083")
    assert 8 * F(".062083") * (3 * BETA + F(".00067")) / 12 < F(".000467")
    cost = F(0)
    gains = []
    prev = None
    for j, l, x in schedule():
        assert j == len(gains) and F(".5") < x < 1 and l > 0
        cost += F(1, l)
        odds = logs(x / (1 - x))
        kappa = 1 + logs(1 - x)[0] + PL * odds[0]
        g = 9 * kappa - logs(pressure(x, l))[1] / l - (1 - DL)
        gains.append(g)
        if prev is not None:
            assert prev - 9 * PU * odds[1] - F(8, l) > F(".000006")
        prev = 9 * PL * odds[0]
    assert len(gains) == 15 and cost < F(".984406")
    assert prev - PU * logs(SIG / (1 - SIG))[1] > F(".000006")
    assert sum(gains) > F("1.48508")
    assert DL + F("6.515") * (1 - DL) < F("1.275996")
    assert 9 * kl(PL, F(".6"), 0) > F(".025")
    assert logs(1 + 36 * F(1, 5) ** 4)[0] / 2 > F(".025")
    u = (4 * DU - 1 + BETA) / 3
    w = 31 * u + DU * (1 + F(31, 285) + F(64, 95))
    assert u < F(".934451") and w < F("30.661227") and 3 * w / 2 < F("45.99185")
    print(
        "15 orders verified. Total saving exceeds 1.48508 J. Price coefficient <= 45.99185."
    )


def check_split():
    tau = F(".68")
    alpha = logs(3)[1]
    c = max(9 * kl(x, tau) + 8 * (alpha * x - 1) for x in (PL, SIG))
    assert c < F(".120777")
    z = {r: logs(bias(r, tau)) for r in range(1, 10, 2)}
    assert z[5][0] > z[3][1]
    for r in (1, 7, 9):
        f = F(r * r - 9, 16)
        lower = (1 - f) * z[3][int(f > 1)] + f * z[5][int(f < 0)]
        assert z[r][1] < lower
    assert c + F(199, 200) * z[3][1] + F(1, 200) * z[5][1] < -F(".00124")
    # Verify that the secant really has the stated pair count normalization.
    for a in range(10):
        assert (9 - 2 * a) ** 2 == 81 - 4 * a * (9 - a)
    print("Pair-disagreement cutoff and secant bounds passed.")


def binary_moment(t):
    masses = [
        63**w * 37 ** (t - w) for w in (parity(x, t).bit_count() for x in range(1 << t))
    ]
    squared = direct_convolution(masses, masses)
    return F((1 << t) * sum(x * x for x in squared), 100 ** (4 * t))


def check_fourth():
    exact = exact_moments(TILT, 4, 4)
    assert RADIX <= 36000 and 3**DEPTH <= 36000 * RADIX
    # The error of the next partial power grows by < 5/S if the
    # preceding error is at most 200000/S.
    assert 2 * (1 + F(200000, UNIT)) + 2 < 5
    assert 36000 * 5 < 200000
    assert 200000 * (2 + F(200000, UNIT)) + 2 < 500000
    assert DEPTH * ((1 - TILT) ** 64 + F(1000004, UNIT) / TILT) < ERROR
    entries = list(read("trit_fourth"))
    assert len(entries) == DEPTH
    for i, (*params, value) in enumerate(entries, 1):
        assert tuple(params) == seed(i)
        assert value >= 0 and value % 2 == 0
        n = 2 * 3 ** (i - 1)
        m = F(value, UNIT**2)
        if i <= 4:
            assert abs(m - exact[i - 1]) < F(1, 10**6)
    assert n < 200**4
    root = F(isqrt(isqrt(floor(m * 10**48))) + 1, 10**12)
    assert root**4 > m
    upper = (root + 200 * ERROR) ** 4
    assert upper < F(".00337234")
    c3 = F(".004858")
    assert logs(1 + upper)[1] < c3
    assert c3 + 4 * logs(SIG * (1 - TILT) / ((1 - SIG) * TILT))[1] < 0
    c2 = F(".001")
    assert logs(1 + binary_moment(6) - binary_moment(5))[1] < c2
    assert c2 + 4 * kl(PU, F(".63")) < BETA
    assert PU * c3 + 4 * kl(PL, TILT) < BETA
    print("Fourth moments, root seeds, error budget and change of tilt passed.")


def check_arrays():
    # Test the oriented one-bit majorant on all 9 by 2 arrays up to
    # row flips. Check full cyclic translations independently at b=1,...,5.
    x = F(63, 100)
    for l in (2, 3):
        bound = pressure(x, l)
        a, b = 2 * x, 2 - 2 * x
        assert (
            bound
            == sum(
                comb(l, r) * ((a**r * b ** (l - r) + a ** (l - r) * b**r) / 2) ** 9
                for r in range(l + 1)
            )
            / 2**l
        )
        if l == 2:
            t = (2 * x - 1) ** 2
            for flips in range(10):
                assert (
                    (1 + t) ** flips * (1 - t) ** (9 - flips)
                    + (1 - t) ** flips * (1 + t) ** (9 - flips)
                ) / 2 <= bound
        for length in range(1, 6):
            n = 1 << length
            weights = [parity(y, length).bit_count() for y in range(n)]
            vals = [63**w * 37 ** (length - w) for w in weights]
            # The first column can be translated to zero.
            total = 0
            for offsets in product(range(n), repeat=l - 1):
                total += (
                    sum(
                        vals[y] * prod(vals[(y + t) % n] for t in offsets)
                        for y in range(n)
                    )
                    ** 9
                )
            assert F(total, n ** (8 + l) * 50 ** (9 * l * length)) <= bound**length
    print("One-bit orientation and common translations through five bits passed.")


def check_offsets():
    m, k, h, b, L = 12, 8, 6, 2, 5
    q, d = 1 << m, 3**k
    v_max = (d + k * d // (3 * q)) >> h
    # For every viable prefix, test the shared next digit and the rounding
    # budget, including negative lifts. State is computed on the low input.
    for v in range(-v_max, v_max + 1):
        z = ((q << h) * v) // d
        for j in range(L):
            s = j * b
            for a in range(1 << s):
                w = 0
                t = a + z
                for step in range(1, s + 1):
                    w += t % 2
                    t = (3 * t + 1) // 2 if t % 2 else t // 2
                    if 3**w < 1 << step or w > k:
                        break
                else:
                    offset = ((1 << (m + h - s)) * v) // (3 ** (k - w))
                    e = t - (3**w * a >> s) - offset
                    assert abs(e) * (1 << s) <= (m + 4) * 3**w
                    for u in range(1 << b):
                        assert parity(a + z + (u << s), s + b) >> s == parity(
                            t + 3**w * u, b
                        )
    print(
        "Exact common translations and offset errors checked for every surviving prefix."
    )


def check_intersections():
    hist = {params: {} for params in CASES}
    for m, k, h, score, count in read("shared_digits"):
        assert count % factorial(9) == 0
        hist[m, k, h][score] = count
    for (m, k, h), selected in hist.items():
        q, d = 1 << m, 3**k
        V = (d + k * d // (3 * q)) >> h
        assert 2 * V + 1 < d
        # Independent totals by folding frequencies of exact differences.
        counts = Counter()
        for x, c in words(m, k):
            for v in range(-V, V + 1):
                counts[c - ((q << h) * v % d)] += 1
        assert sum(comb(x, 9) * factorial(9) for x in counts.values()) == sum(
            selected.values()
        )
        del counts
        assert max(selected) * 100 < 1798 * m
        if m <= 14:
            direct = Counter()
            for diff, hits in fibers(m, k, h).items():
                A = (-diff * pow(d, -1, q)) % q
                for rows in combinations(hits, 9):
                    assert all((A + z) % q == x for v, z, x in rows)
                    ps = [parity(x, m) for _, _, x in rows]
                    ws = [sum((x >> i) & 1 for x in ps) for i in range(m)]
                    direct[sum(w * (9 - w) for w in ws)] += factorial(9)
            assert direct == selected
    print(
        "Six ordered distinct counts verified. Small histograms agree with column splits."
    )


def check_centered():
    # Direct signed and absolute sums, using a full enumeration of the
    # high digits on a smaller model with enough lifts for nine-tuples.
    small = (6, 4, 4, 0)
    m, k, h, i = small
    _, _, _, _, n, hits, signed, absolute = centered(*small)
    M = 1 << (n - i)
    sets = [{} for _ in range(1 << i)]
    for diff, row in fibers(m, k, h).items():
        for v, _, _ in row:
            sets[diff % (1 << i)].setdefault(v, set()).add((diff % (1 << n)) >> i)
    expected = [0, 0, 0]
    for low in sets:
        for ys in combinations(low.values(), 9):
            for y in range(M):
                term = prod(M * (y in s) - len(s) for s in ys)
                expected[0] += all(y in s for s in ys)
                expected[1] += term
                expected[2] += abs(term)
    assert tuple(z * factorial(9) for z in expected) == (hits, signed, absolute)
    assert absolute
    a = list(range(-8, 12))
    b = coefficients(a)
    for j in range(len(a)):
        update(b, a[j], 77)
        a[j] += 77
        assert b == coefficients(a)
    totals = Counter()
    for m, k, h, _, v in read("shared_digits"):
        totals[m, k, h] += v
    rows = list(read("centered"))
    assert [r[:4] for r in rows] == [
        (*key, i) for key, cuts in CUTS.items() for i in cuts
    ]
    for m, k, h, i, n, hits, signed, absolute in rows:
        assert hits == totals[m, k, h] and abs(signed) <= absolute
        assert (absolute - signed) % (2 * factorial(9)) == 0
        assert 3 << (n - 1) <= (3 + k) * 3**k < 3 << n
    print("Signed and absolute centered products checked against literal enumeration.")


def check_addresses():
    # Every fixed upper address gives the same number by interval counting
    # and by summing endpoint matches, with first-block multiplicities.
    for m in range(6, 13):
        b = m // 3
        length = m + b
        modulus = 1 << length
        intervals = Counter()
        by_shift = Counter()
        survivors = []
        for x in range(1 << m):
            t = x
            power = 1
            for j in range(1, m + 1):
                if t % 2:
                    t = (3 * t + 1) // 2
                    power *= 3
                else:
                    t //= 2
                if power < (1 << j):
                    break
            else:
                survivors.append((t, power))
        for u in range(1 << b):
            for t, power in survivors:
                y = (t + power * u) % (1 << b)
                for j in range(1, b + 1):
                    if y % 2:
                        y = (3 * y + 1) // 2
                        power *= 3
                    else:
                        y //= 2
                    if power < (1 << (m + j)):
                        break
                else:
                    by_shift[u] += 1
        for x in range(modulus):
            word = parity(x, length)
            if all(
                3 ** ((word % (1 << j)).bit_count()) >= 1 << j
                for j in range(1, length + 1)
            ):
                intervals[x >> m] += 1
            # Reconstruct the four inverse block contributions and final bits.
            total = W = 0
            for s in range(0, length, b):
                bits = (word >> s) % (1 << b)
                c = 0
                for j in range(b):
                    if (bits >> j) % 2:
                        c = 3 * c + (1 << j)
                        W += 1
                total -= (c << s) * pow(3, -W, modulus)
            assert x == total % modulus
        assert intervals == by_shift
    print("Four-block inverse addresses and all upper intervals agree through m=12.")


def check_discard():
    # Count completions with a specified empirical table directly.
    # Complement strings and the list of row weights are fixed.
    for width in range(1, 6):
        for complement in range(1 << width):
            hist = Counter()
            for u in range(1 << (2 * width)):
                table = [0] * 8
                for j in range(width):
                    table[4 * ((complement >> j) & 1) + ((u >> (2 * j)) & 3)] += 1
                hist[tuple(table)] += 1
            for tab, ways in hist.items():
                assert ways * prod(factorial(t) for t in tab) == factorial(
                    sum(tab[:4])
                ) * factorial(sum(tab[4:]))
    for r in range(1, 9):
        assert F(r, 8000) / (1 - F(8 - r, 8)) == F(1, 1000)
    assert F(".062083") * entropy(F(".00014"), 0) < F(1, 8000)
    print("Conditional table counts and all eight absorption exponents passed.")


def check_change_of_measure():
    # Exhaust the tilted binary tree for three tuples, including repeats.
    m, k, h = 10, 7, 5
    q, d = 1 << m, 3**k
    tau = F(17, 25)
    a, b = 2 * tau, 2 - 2 * tau
    tmap = dict(words(m, k))
    best = max(fibers(m, k, h).values(), key=len)
    for vs in ([0] * 9, [v for v, _, _ in (best * 9)[:9]], list(range(-4, 5))):
        zs, rs = zip(*(divmod((q << h) * v, d) for v in vs))
        ps = [[parity((A + z) % q, m) for z in zs] for A in range(q)]
        total = weighted = hits = 0
        for A, row in enumerate(ps):
            prob = normalizer = 1
            for j in range(m):
                w = sum((x >> j) & 1 for x in row)
                flip = sum((x >> j) & 1 for x in ps[A ^ (1 << j)])
                assert w + flip == 9
                M = bias(abs(2 * w - 9), tau)
                prob *= a**w * b ** (9 - w) / (2 * M)
                normalizer *= M
            total += prob
            xs = [(A + z) % q for z in zs]
            if (
                all(x in tmap for x in xs)
                and len({tmap[x] - r for x, r in zip(xs, rs)}) == 1
            ):
                hits += 1
                weighted += prob * normalizer
        assert total == 1 and weighted == F(hits, q) * (a**k * b ** (m - k)) ** 9
    print("Full tilted probability trees and terminal quotient filters passed.")


if __name__ == "__main__":
    check_constants()
    check_split()
    check_fourth()
    check_arrays()
    check_offsets()
    check_intersections()
    check_centered()
    check_change_of_measure()
    check_addresses()
    check_discard()
