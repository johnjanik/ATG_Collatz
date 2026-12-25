"""Rational certificates for predicting a common bit from successful partners."""

from fractions import Fraction as F
from functools import cache
from itertools import pairwise
from math import isqrt

from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs


# Each tuple gives sample size, log-odds slope and cap, c, v and g.
def rule(n, l, b, c, v, g):
    return n, F(l, 8), F(b), F(c), F(v), F(g)


RULES = [
    rule(160, 6, 10, "73.904", "59.931", ".989"),
    rule(160, 4, 7, "51.634", "41.903", ".981"),
    rule(56, 3, 6, "17.582", "18.501", ".832"),
    rule(40, 2, 4, "6.718", "9.457", ".650"),
    rule(40, 1, 3, "2.309", "4.968", ".461"),
    rule(56, 1, 3, "4.093", "6.773", ".566"),
    rule(32, 1, 3, "1.545", "3.996", ".390"),
    rule(40, 2, 4, "7.284", "9.597", ".667"),
    rule(56, 2, 4, "12", "12.794", ".775"),
    rule(32, 6, 12, "24.006", "23.602", ".763"),
    rule(24, 6, 12, "16.229", "17.945", ".667"),
]
# Use a mixture on two blocks. The weights are in hundredths.
STAGES = [[(0, 100)]] * 6 + [
    [(0, 10), (1, 90)],
    [(2, 100)],
    [(3, 100)],
    [(4, 63), (5, 37)],
    [(6, 100)],
]


@cache
def log_loss(x):
    """Upper bound on log2(1 + 2^x) for x a multiple of 1/8."""
    if x < 0:
        return x + log_loss(-x)
    assert (x * 8).denominator == 1
    unit = 1 << 48
    a = unit**8 << int(8 * x)
    for _ in range(3):
        a = isqrt(a) + 1
    return logs(1 + F(a, unit))[1]


def gains(q, slope, cap):
    return [
        1 - log_loss(max(-cap, min(cap, slope * (q - 2 * i)))) for i in range(q + 1)
    ]


def subdivide(values):
    """Bernstein coefficients on the two halves, by de Casteljau."""
    left, right = [], []
    while values:
        left.append(values[0])
        right.append(values[-1])
        values = [(x + y) / 2 for x, y in pairwise(values)]
    return left, right[::-1]


@cache
def tangent(x):
    # Return an upper affine bound on binary entropy on the whole unit interval.
    return -logs(1 - x)[0], -logs(x)[0]


def certify(rule):
    q, slope, cap, c, v, g = rule
    values = [
        a - g + v * (PL - F(i, q)) + c * DL for i, a in enumerate(gains(q, slope, cap))
    ]

    def visit(a, b, coeffs, depth):
        z = (a + b) / 2
        l, r = tangent(z)
        start = c * ((1 - a) * l + a * r)
        step = c * (b - a) * (r - l) / q
        if all(val >= start + i * step for i, val in enumerate(coeffs)):
            return 1, depth
        assert depth < 18
        left, right = subdivide(coeffs)
        u, d = visit(a, z, left, depth + 1)
        w, e = visit(z, b, right, depth + 1)
        return u + w, max(d, e)

    return visit(F(0), F(1), values, 0)


def parameters(stage):
    assert all(w > 0 for _, w in stage) and sum(w for _, w in stage) == 100
    return tuple(sum(RULES[i][j] * w for i, w in stage) / 100 for j in (3, 4, 5))


def check_votes():
    alpha = logs(3)[1]
    assert SIG * alpha - entropy(SIG, 0) < F(".062083")
    assert entropy(SIG, 0) > F(".945")
    assert 1 - DU > F(".05")
    assert kl(SIG, PL) < F(".0001")
    lo = PL * logs(PL / (1 - PL))[0]
    hi = PU * logs(PU / (1 - PU))[1]
    assert 1 + DU / lo < F("2.95") and lo * F("2.05") > 1
    for i, row in enumerate(RULES):
        leaves, depth = certify(row)
        assert row[0] <= 160 and min(row[1:]) > 0
        print("Vote rule, leaves, depth", i + 1, leaves, depth)
    assert 1 / F(".062083") > F("16.1") and 1 / (1 - DL) > F("19.98")
    for i, ratio, theta in [(9, "15.1", ".84"), (10, "18.98", ".72")]:
        q, _, _, c, v, g = RULES[i]
        assert PL * v > hi * (1 + c) and q * lo > PU * v
        margin = (
            (g - 1 + DL) * F(ratio)
            - c * F(".015")
            - q * (DU - F(theta))
            - 8 * F(theta)
            - F(".002")
        )
        print("Divergence test, level and margin", theta, float(margin))
        assert margin > F({9: ".1649", 10: ".1854"}[i])
    delta = DU - F(".94995")
    growth = F("2.95")
    shift = F("2.05") * delta
    heights = [F(0)]
    for _ in STAGES:
        heights.append(growth * heights[-1] + shift)
    assert len(heights) == 12 and sum(heights) < F("1.298")
    assert (12 + sum(heights)) * F(".062083") < 1
    a = base = F(0)
    for stage in reversed(STAGES):
        c, v, g = parameters(stage)
        z = min(F(0), a + PL * v - hi)
        base += g - 1 + DL - c * delta + z * shift
        a = g - 1 + DL - c * DU - PU * v + lo + z * growth
    base += min(F(0), a + 159 * lo) * shift
    margin = base - F(".002") - 160 * delta - 8 * F(".94995")
    print("Unconditional height sum and margin", float(sum(heights)), float(margin))
    assert margin > F(".2041")
    for i, r, level in [(7, 19, ".931"), (7, 18, ".934"), (8, 15, ".941")]:
        q, _, _, c, v, g = RULES[i]
        assert PL * v >= hi and q * lo >= PU * v and g - 1 + DU - c * DL < 0
        delta = DU - F(level)
        base = (r - 1) * (g - 1 + DL - c * delta) + (g - 1 + DL - c * DU) * F(".03")
        margin = base - F(".002") - q * delta - 8 * F(level)
        print("Low-height windows, level, margin", r, level, float(margin))
        assert margin > F({15: ".2930", 18: ".2111", 19: ".2225"}[r])


if __name__ == "__main__":
    check_votes()
