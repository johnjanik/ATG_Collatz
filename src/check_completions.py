"""Check the fixed-completion estimates with rational and integer arithmetic."""

import sys
from fractions import Fraction as F
from math import ceil, comb

from carry_pressure import SCALE, primitive, weights
from check_carries import fourth_root_upper
from check_compatible import check_binary, rates
from check_increments import read
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs
from completion_cells import CASES, rows
from completion_dual import LEVEL, ORDER, verify
from completion_rank import OPTION


def check_counts():
    table = list(read("completion_cells"))
    assert len(table) == 40 and table == [row for case in CASES for row in rows(*case)]
    test = [row for row in table if row[:3] == (19, 12, 10)]
    assert [row[7] for row in test] == [2652, 904, 319, 127, 47, 19, 10]
    assert [row[10] for row in test] == [366, 229, 125, 74, 35, 19, 10]
    assert test[2][-1] == 5269540542
    print("Reconstructed all 40 projected counts and full histograms.")


def estimates():
    # All logs are base two.
    a, b = logs(3)
    assert PL * b < 1 and PU * a > 1
    assert DL < entropy(PU, 1) < entropy(PL, 0) < DU
    assert 1 - DL < F(".05005")
    assert b * SIG - entropy(SIG, 1) < F(".062083")
    v = logs(SIG / (1 - SIG))[1]
    assert (1 + PU * v) / (1 - DL) < F("30.2")
    assert 1 / (1 - DL) > F("19.98") and 1 / (1 - DU) < 20
    # x/J increases up to SIG (bound the numerator of its derivative).
    assert a * (1 - DU) > (b * SIG - 1) * (b + v)
    assert (b * SIG - 1) / (a * SIG - entropy(SIG, 0)) < F(".13")
    assert sum(b**i for i in range(4)) * b < 15
    assert (ORDER, LEVEL) == (3000, F(".94993"))
    lam, tau = F(".6308"), F(".631")
    c2 = F(".000011")
    c3 = F(".0020075")
    beta = c3 + 4 * kl(PL, tau) / PL
    assert lam < PL < PU < tau and beta < F(".002008")
    excess = kl(SIG, lam) + c2 / 4 + beta * PU * F(".062083") / 3
    assert excess < F(".000114") and 8 * F(".000114") < F(".001")
    assert kl(PU, lam) + c2 / 4 + beta * PU * F(".05005") / 3 < F(".000025")
    uniform = 8 * (kl(SIG, lam) + c2 / 4 + beta * F(".019"))
    minimum = 8 * (kl(PU, lam) + c2 / 4 + beta * F(".060"))
    assert max(uniform, minimum) < F(".001")
    assert PL * (1 - DU) > F(".03") and PU * (1 - DL) + F(".21") < PL
    print("Separated runs, ninth exponents", float(uniform), float(minimum))
    first = 4 * (DU + kl(PU, lam)) / 3 - F(1, 3) + c2 / 3 + beta * PU / 3
    slope = -logs(1 - lam)[0] + c2 / 4
    assert first < F(".93371") and slope < F("1.43754")
    slope_lo = -logs(1 - lam)[1] + c2 / 4
    assert F(".93371") - slope_lo / 20 < F(".862")
    print(
        "Projection loss, tail intercept and slope", *map(float, (excess, first, slope))
    )
    # Size of the alternative product, projection concentration and suffix thinning.
    f, g = F(".879"), F(".947")
    assert g - f > 1 - DL and 0 < DL - g < DU - g < F(".003")
    assert DL * (DL - f) - 4 * (1 - DL) / 3 > F(".0006")
    assert DL * (DL - F(".790")) - (1 - DL) - b * F(".060") > F(".006")
    loss = 8 * (1 - DU) * (DL - g)
    assert loss > F(".00118")
    thin = F(".000008")
    assert (DU - F(".9498")) * (1 - DL) < thin
    assert loss - 9 * thin > F(".00111")
    print("Alternative moment exponent at least", float(loss))


def tilted_rate(binaries):
    # Reduced fraction for the depth-20 primitive sum after rounding.
    t = F(".6157")
    w = weights(20, t)
    assert SCALE == 1 << 17
    assert sum(comb(20, i) * v * v for i, v in enumerate(w)) < 998244353 * 3221225473
    assert max(w) < 998244353
    value = F(2362461817916448132527336122932661, 2**129)
    if binaries:
        assert value == primitive(20, t)
    upper = (fourth_root_upper(value) + F(32, SCALE)) ** 4
    assert logs(1 + upper)[1] < F(".00000513")
    return F(".00000513")


def price(binaries):
    lam, last = F(".6308"), F(".6157")
    c = tilted_rate(binaries)
    base = DU + kl(PU, lam) + (DU + kl(PU, last) - 1) / 3 + (3 * F(".001267") + c) / 12
    # Use a lower slope for the reduction, then evaluate at SIG.
    gain = logs(lam / (1 - lam))[0] - logs(last / (1 - last))[1]
    gain_hi = logs(lam / (1 - lam))[1] - logs(last / (1 - last))[0]
    assert 0 < gain <= gain_hi < F(".093")
    addr = base - gain * (SIG - PU)
    assert addr < F(".933358")
    assert OPTION == (18, 59750, 20, 236, 7, 64, 131)
    table = list(read("completion_rank"))
    assert [r[7:] for r in table[:96]] == [r[7:] for r in read("anchor_rank")]
    cert = rates(OPTION, table)
    r = min(cert, key=lambda i: cert[i][2])
    bound, eta, rate = cert[r]
    print("Best rank certificate", r, float(bound), float(eta), float(rate))
    assert r == 236 and bound < F(".00657670711") < (eta - 1) * eta**235
    assert eta == F("1.003144647")
    rate = F(ceil(10**8 * rate), 10**8)
    assert rate == F(".00452965")
    ex = rate + 36 * kl(PU, F(".5975"))
    er = 36 * kl(PU, lam)
    slope = 17 * F("1.000639") / 2 - ex + er
    assert 64 * (slope - er) * logs(3)[0] > 14 * 95 * gain_hi
    # The combined coefficient of ex is 1 - (alpha*SIG - 1), positive.
    assert 1 < logs(3)[0] * SIG < logs(3)[1] * SIG < 2
    rank = 1 + 18 * (2 * DU - 1) + ex + slope * (logs(3)[1] * SIG - 1)
    group = (14 * (95 * addr + 4 * DU / 3) + 64 * rank) / 78
    assert rank < F("17.392140") and group < F("30.412760")
    assert 3 * group / 2 < F("45.61914")
    print(
        "Rate, address at upper weight, rank, grouping, price",
        *map(float, (rate, addr, rank, group, 3 * group / 2)),
    )


if __name__ == "__main__":
    check_counts()
    estimates()
    verify(list(read("completion_dual")))
    binaries = "--binaries" in sys.argv
    price(binaries)
    if binaries:
        check_binary()
