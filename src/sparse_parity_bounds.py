"""Rational enclosures for the sparse parity paper. No floating point decisions."""

from fractions import Fraction as F

from post_mark_bounds import hi, lo

p = F(".55")
penalty = F("1.725")
th0, th1 = F(".561859507142914"), F(".561859507142916")
d = F(".001")
tau = F(1, 6)
beta = F(".575")


def cells():
    """Maximize over the four corners of each marked-parity rectangle."""
    for u in (F(".5"), F(1)):
        # Coefficients of V**2, V, 1 after moving beta*q to the left
        base = (-u, tau, u * F(".005") - tau * tau / 2 - F(".0025"))
        for plus in (0, 1):
            for minus in (0, 1):
                a, b, c = base
                for sign, flag in ((1, plus), (-1, minus)):
                    if flag:
                        a += u / 4
                        b += sign * (u - beta) / 2
                        c += u / 4 - beta / 2
                assert a < 0 and c - b * b / (4 * a) <= 0
    assert tau * F(".1") - tau * tau / 2 - F(".0025") - F(".0002") > F(".00007")
    assert beta / (2 * tau) == penalty
    assert F(".79193428") - F(".75") * F(".94995554") - F(".073") > F(".0064")
    assert F(".79193428") - F(".25") - F(".534") > F(".0064")
    assert F(".75") - F(".74") - hi(3) / 50000 > F(".009")
    assert F(".0064") - F(5, 50000) == F(".00630")


def entropy(x, upper=False):
    f = lo if upper else hi
    return -x * f(x) - (1 - x) * f(1 - x)


def profile(s):
    """Enclose b(s) via the smaller positive root."""
    low = F(0)
    high = F(".032")

    def eq(z):
        return (1 - d) * z * z - s * z + d

    assert eq(high) < 0
    for _ in range(70):
        mid = (low + high) / 2
        if eq(mid) > 0:
            low = mid
        else:
            high = mid
    b0 = (
        entropy(d)
        - (1 + s) / 2 * hi(1 + high)
        - (1 - s) / 2 * hi(1 - low)
        + d * lo(low)
    )
    b1 = (
        entropy(d, True)
        - (1 + s) / 2 * lo(1 + low)
        - (1 - s) / 2 * lo(1 - high)
        + d * hi(high)
    )
    return b0, b1, 2 * low / (1 - low), 2 * high / (1 - high)


def saving(w, r, upper=None, deep=False):
    y = w if upper is None else upper
    v = 2 - F("1.26") / lo(3) if deep else 2 * th0
    return v * lo(1 + w) - 2 * hi(1 + p * y) + r * lo(1 - penalty * y)


def rates():
    assert th0 < 2 / hi(3) - F(".7") < 2 / lo(3) - F(".7") < th1
    assert (
        F(".003120294233")
        < -d * hi(F(".115"))
        < -d * lo(F(".115"))
        < F(".003120294234")
    )
    assert (entropy(F(".532")) + entropy(d) - 1) / 2 > F(".004225")
    assert d / (1 - d) / F(".032") ** 2 < 1
    b0, b1 = F(".003064698329"), F(".003064698330")
    w0, w1 = F(".017538524801"), F(".017538524802")
    for t in (th0, th1):
        x, y, w, v = profile(2 * t - 1)
        assert b0 < x < y < b1 and w0 < w < v < w1
    assert 2 * (entropy(d) - b1) > F(".01668611")
    assert 2 * (F(".003120294234") - b0) < F(".000111192")
    assert saving(w0, F(".008"), w1) > F(".00013251")
    assert saving(w0, F(".0105"), w1) > F(".00002170")
    assert saving(F(".14"), F(".0105"), deep=True) > F(".00956")
    assert saving(F(".0001"), F(".0137")) > F(".0000000084")
    assert 2 * (th0 - p) / penalty > F(".01375")
    assert F(".00630") - 2 * F(".003120294234") > F(".000059")
    assert F(".00013251") - F(".000111192") > F(".000021")
    # Hahn exterior growth under the tilted binomial bound, in bits per m.
    w = F(".03")
    cost = 2 * d * d * (1 + w) / (F(".5608") * w * F(".6931"))
    assert cost < F(".00017671")
    assert saving(w, F(".0065")) > F(".00020152")
    assert saving(w, F(".0065")) - cost > F(".000024")
    # The exponent is decreasing in theta.
    for t in (th0, th1):
        a = (t + d) * lo(1 + d / t) + (t - d) * lo(1 - d / t)
        b = (t + d) * hi(1 + d / t) + (t - d) * hi(1 - d / t)
        assert F(".00000128385") < a / 2 < b / 2 < F(".00000128387")
    # Actual continuations on relaxed joins.
    assert F(".0001") * (1 - entropy(F(".50005"), True)) > 10200 * F("1e-17")
    assert F(".98") * F(".37") * lo(3) - (1 - lo(3) / 2 + hi(3) / 20000) * F(
        "1.02"
    ) > F(".36")
    for q, r in [(F(".37"), F(".9453")), (F(".625"), F(".9490"))]:
        assert F(".98") * entropy(q) + F(".02") - F(".004") * hi(3) - 2 * F("1e-18") > r
    assert profile(F(".12728"))[1] < F(".003021")
    assert profile(F(".12238"))[1] < F(".003082")
    assert F(".02") - F(".004") * hi(3) > F(".013")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    cells()
    rates()
    print(
        "Certified cell inequalities, profile, mark exponents, Hahn and relaxed joins."
    )
