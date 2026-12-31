"""Deterministic checks for the response to paths.tex. Requires Python 3.11+."""

from decimal import Decimal as D, getcontext
from math import comb
from fractions import Fraction as F
from itertools import product

getcontext().prec = 55
ln2 = D(2).ln()
alpha = D(3).ln() / ln2
p = 1 / alpha
beta = D("1.4") * alpha - 2
d = -(p * p.ln() + (1 - p) * (1 - p).ln()) / ln2
nu = D("0.79193428")
gamma = 1 + beta - (1 - beta) / alpha
gamma_G = max(1 - p, d * (2 - alpha))
theta = 2 * p - D("0.7")
margin = 2 * (theta - D("0.55")) - D("0.0135")
assert D(".74") * d < gamma < D(".726159")
assert nu - gamma > D(".06577603")
assert nu - gamma - (D(".1") - D(".0020783825")) / 2 > D(".01681523")
assert nu - gamma_G > D(".39766711")
assert margin**2 / (100 * ln2) > D(".0000015")
assert 4 * (theta - D(".55")) ** 2 / ln2 > D(".00081")
assert (D(".01") ** 2) / ln2 > D(".00014")
assert D(".75") + 2 * (D(".55") * alpha - 1) - alpha / 1000 > D(".491")
assert nu - D(".75") * D(".94995554") - D(".073") > D(".0064")
assert D(".004") + D(".001") + D(6).ln() / ln2 / 100 + D(".04") < D(".07085")
print("gamma, gap, ordinary spread", gamma, nu - gamma, nu - gamma_G)
print("Delta and pre-threshold rate", margin, margin**2 / (100 * ln2))


# Archived m=60 batch 0, data/recurring_deficits_credits.csv
net = 174562906112 + 35665773824 + 930304 - 81234697984 - 127506120704
assert net == 1488791552
net_percent = 100 * D(net) / (8 * 93295573248)
assert round(net_percent, 7) == D(".1994724")
print("net percent, m=60 batch 0", net_percent)


def trajectory(n, length):
    """Yield actual states, counts and the little-endian input parity record."""
    x, w, bits = n, 0, 0
    yield x, w, bits
    for i in range(length):
        b = x & 1
        x = (3 * x + 1) // 2 if b else x // 2
        w += b
        bits += b << i
        yield x, w, bits


def window_count(r, s, u, v, lo, hi, m=14, modulus=6):
    # Evaluate all formal parity words using the affine constant.
    total = 0
    for word in range(1 << (hi - lo)):
        if word.bit_count() != v - u:
            continue
        c, w = 0, u
        for j in range(hi - lo):
            if word >> j & 1:
                w += 1
                c = 3 * c + (1 << j)
            if 3 ** (50 * w) < 1 << (50 * (lo + j + 1) - 37 * m):
                break
        else:
            total += (3 ** (v - u) * r + c - (s << (hi - lo))) % modulus == 0
    return total


def actual_class():
    # Recheck the published class. There is no fitted threshold.
    m, mod = 14, 6
    high, found = 0, []
    labels = ((1, 0), (2, 19), (5, 26), (4, 36))
    cuts = (0, 28, 42, 56)
    for n in range(1 << m, 2 << m):
        path = list(trajectory(n, 4 * m))
        if any(3 ** path[j][1] < 1 << j for j in range(1, 2 * m + 1)):
            continue
        u = path[2 * m][1]
        if 5 * u >= 7 * m or 3 ** (5 * (path[-1][1] - u) + 7 * m) < 1 << (20 * m):
            continue
        if any(
            3 ** (50 * path[j][1]) < 1 << (50 * j - 37 * m)
            for j in range(2 * m, 4 * m + 1)
        ):
            continue
        high += 1
        if tuple((path[j][0] % mod, path[j][1]) for j in cuts) == labels:
            found.append((n, path[28][0], path[42][0], path[-1][0]))
    assert high == 38
    assert found == [(17887, 77456, 10343, 37282), (26863, 116318, 15527, 55966)]
    A = window_count(2, 5, 19, 26, 28, 42)
    B = window_count(5, 4, 26, 36, 42, 56)
    assert (A, B) == (1163, 174) and (A * B) // len(found) == 101181
    print(
        "m=14, high class size, formal size, ratio",
        len(found),
        A * B,
        A * B // len(found),
    )


def score(length, threshold, a):
    return sum(
        comb(length, j) * 11**j * 9 ** (length - j)
        for j in range(max(0, threshold - a), length + 1)
    )


def check_timing():
    # Exact arithmetic for a toy sequential rule. This checks timing and
    # telescoping, not the asymptotic graph estimates.
    n = 10
    count = 0
    for bits in product((0, 1), repeat=n):
        for k in range(n + 1):
            flagged = False
            a = marks = early = late = 0
            for i, b in enumerate(bits):
                r = n - i - 1
                h = k - a - 1
                at_risk = comb(r, h) * 11**h * 9 ** (r - h) if 0 <= h <= r else 0
                change = (20 * b - 11) * at_risk * 20**i
                if marks >= 2:
                    late += change
                else:
                    early += change
                if not flagged and marks >= 2:
                    assert score(n - i, k, a) * 20**i == score(n, k, 0) + early
                    flagged = True
                marks += int(b == 1 and (a + i) % 3 == 0)
                a += b
            assert score(n, k, 0) + early + late == int(a >= k) * 20**n
            count += 1
    print("word and threshold checks", count)
    # Even adapted tests do not give a predictable final membership.
    assert F(1, 2) * (1 - F(1, 2)) == F(1, 4)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    actual_class()
    check_timing()
