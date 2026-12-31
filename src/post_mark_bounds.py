"""Integer certificates for the post-mark exponents. Python 3.11+, no packages."""

from array import array
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import cache


def reverse_envelope():
    """Compute the twelve-gap upper bound rounded UP at every addition.

    Use whole warm-up cycles followed by one recorded cycle. The initial value bounds the infinite tail.
    Warm up for at least 120 updates, then store all residues.
    """
    unit = 10**12
    prev = array("Q", [0, unit, unit])
    maxima = []
    for k in range(1, 13):
        mod = 3 ** (k + 1)
        nxt = array("Q", [0]) * mod
        value = 3 * max(prev)
        x = 1
        warm = 1 + 119 // (2 * (mod // 3))
        for sweep in range(warm + 1):
            for _ in range(2 * (mod // 3)):
                bonus = prev[(x - 1) // 3] if x % 3 == 1 else 0
                value = (37 * (value + bonus) + 49) // 50
                x = (x + (x & 1) * mod) // 2
                if sweep == warm:
                    assert not nxt[x] and x % 3 and value > 0
                    nxt[x] = value
            assert x == 1
        maxima.append(max(nxt))
        prev = nxt
    assert maxima[-1] < 978 * 10**9
    return maxima


def bit_constant(tnum, rnum, limit):
    """Certify the two-point maximum for t=tnum/100, r=rnum/1000.

    On each interval maximize the two pure powers and the product
    separately. The float only proposes an upper bound. Each proposal
    must pass an exact integer power comparison.
    """
    mesh = 8192
    precision = 10**9
    v = 100 - tnum

    def upper(n, d, e):
        guess = int(precision * (n / d) ** (e / 100)) + 2
        assert guess**100 * d**e >= n**e * precision**100
        return guess

    mx = 0
    for i in range(1, mesh // 2 + 1):
        s = 1000 * (upper(i, mesh, 2 * v) + upper(mesh + 1 - i, mesh, 2 * v))
        s += 2 * rnum * upper(i * (mesh - i), mesh**2, v)
        mx = max(mx, s)
    assert mx < limit * precision
    return F(mx, 1000 * precision)


@cache
def log_bounds(x):
    """Rational bounds on log2(x) by binary scaling and the atanh series."""
    assert x > 0
    x = F(x)
    j = 0
    while x < 1:
        x *= 2
        j -= 1
    while x >= 2:
        x /= 2
        j += 1

    def series(u):
        t = (u - 1) / (u + 1)
        lo = 2 * sum(t**k / k for k in range(1, 61, 2))
        return lo, lo + 2 * t**61 / (61 * (1 - t * t))

    a, b = series(x)
    c, d = series(F(2))
    assert F(".6931") < c <= d < F(".6932")
    return j + a / d, j + b / c


def lo(x):
    return log_bounds(F(x))[0]


def hi(x):
    return log_bounds(F(x))[1]


def constants():
    a, b = lo(3), hi(3)
    p0, p1 = 1 / b, 1 / a
    t0, t1 = 2 * p0 - F("0.7"), 2 * p1 - F("0.7")
    A1 = F("1.4") * b - 2
    # h is decreasing on this interval. Use short decimal brackets.
    assert F("0.6309297535") < p0 < p1 < F("0.6309297536")
    for p, test in ((F("0.6309297535"), "upper"), (F("0.6309297536"), "lower")):
        if test == "upper":
            assert -p * lo(p) - (1 - p) * lo(1 - p) < F(".94995554")
        else:
            assert -p * hi(p) - (1 - p) * hi(1 - p) > F(".94995552")
    H = F(".94995554")
    C = hi(F(50, 37))
    nu = F(".79193428")
    assert C < F(".434403")
    assert A1 < F(".219") and 2 * (1 - F(".55") * a) < F(".26")
    assert A1 * H < F(".207991")
    assert A1 * H + C < F(".642394")
    assert H * (1 + A1 - (1 - A1) / b) < F(".689819")
    assert max(A1 + b * t1 - 1, (b - 1) * t1) < C
    for B, D, J, rate in [
        (".26", ".634", ".37", ".592"),
        (".219", ".616", ".396", ".5751"),
    ]:
        assert F(B) + F(J) < F(D)
        assert F(D) * F(".933472") < F(rate)
        assert C * (2 - (F(D) - F(B)) / (b - 1)) < F(rate)
    z, l = F(".12"), F(".013")

    def R(p, r, lower):
        fun = lo if lower else hi
        opp = hi if lower else lo
        return 2 * p * fun(1 + r) + 2 * (1 - p) * fun(1 - r) - opp(1 + r * r / z)

    assert F(".0023667682") < R(t0, l, True) < R(t1, l, False) < F(".0023667684")
    assert 2 * hi(1 + F(".05") * l) < lo(1 + l * l / z)
    assert nu - F(".592") - hi(1 + z) > F(".0364")
    for t, r, d, bound, gap in [
        (".36", ".25", ".125", "1.035", nu - A1 * H),
        (".43", ".105", ".042", "1.014", nu - C),
    ]:
        exponent = hi((1 + z) * F(bound)) + F(d) * hi(F(11, 14) / F(r)) - 2 * F(t) * gap
        assert exponent < F("-.00079")
    assert hi(1 + z) + F(".464") * hi(F(11, 14)) < F(".002063")
    assert hi(1 + z) + F(".466") * hi(F(11, 14)) < F(".001367")
    assert hi(1 + z) + F(".4632") * hi(F(11, 14)) < F(".0023667682")
    assert 2 * (t0 - F(".55")) - F(".0135") > F(".010219")
    # The Taylor gain from varying the tilt across fixed-weight windows.
    assert 2 * lo((1 + l) / (1 - l)) > F(".075")
    assert 4 / ((1 - l * l) * F(".6932")) > F("5.77")
    assert (2 / F(".887") ** 2 + 2 / z) / F(".6931") < 29
    # Additional original-reference absolute estimate.
    L = F(".02146")
    assert R(F(".55"), L, True) > 0
    assert 2 * (t0 - F(".55") - F(".00001")) * lo((1 + L) / (1 - L)) > F(".00146")
    # Construction of near-joins. q=10200 blocks, tolerance 1/20000.
    eps = F(1, 20000)
    x = F(1, 2) + eps
    chi = 1 + x * lo(x) + (1 - x) * lo(1 - x)
    assert 10200 * F("1e-17") < chi * F(".0001")
    assert F("1.02") * eps + F(".00005") < F(".00011")
    assert F(".98") - F("1.02") * (1 - a / 2 + b * eps) > F(".76")
    assert F(".98") * p0 + F(".51") - F(".00011") > 2 * t1
    assert (1 - a / 2) * F(".02") + b * F(".00011") < F(".00433")
    assert (1 - b / 2) * F(".02") - b * F(".00011") > F(".0039")
    assert F(".98") * F(".94995552") + F(".02") - b * F(".004") - 2 * F("1e-18") - F(
        ".00433"
    ) > F(".9402")
    assert (1 - a / 2) * F("1.02") + b * F(".00011") < F(".212")
    with localcontext() as ctx:
        ctx.prec = 15
        e = R(t0, l, True)
        print("R lower", Decimal(e.numerator) / Decimal(e.denominator))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    constants()
    print(
        "two-point enclosures", bit_constant(36, 250, 1035), bit_constant(43, 105, 1014)
    )
    print("upper inverse weights in trillionths", *reverse_envelope())
