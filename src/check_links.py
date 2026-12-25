"""Directed bounds for link projections, packing and the separate ATG price."""

import sys
from collections import Counter
from fractions import Fraction as F
from math import ceil, comb

from carry_pressure import SCALE, weights
from carry_pressure import primitive as binary
from check_carries import fourth_root_upper
from check_completions import tilted_rate
from check_increments import exact_moments, read
from check_shared import DL, DU, PL, PU, SIG, kl, logs
from link_counts import (
    CASES,
    audited,
    check_commutators,
    convolve,
    reconstitute,
    rows,
    square,
)
from link_ternary import DEPTH, NUMERATORS, SIXTH_DEPTH, STORED, TILT, WIDTH, seed
from link_ternary import rows as orbit
from primitive_moments import SCALE as OLD_SCALE
from primitive_moments import convolution, next_trit, primitive
from trit_certificate import UNIT


def bin_sums():
    # Directly compare the two sides of the carry inclusion on all 85 words.
    modulus, low = 3**8, 3**3
    data = audited(12, 8, 8)
    raw = Counter(y for _, y, _ in data)
    bins = Counter(y // low for _, y, _ in data)
    raw_sum, bin_sum = raw, bins
    for order, equal, nearby in [(2, 244359, 899725), (3, 1569221471, 8899792453)]:
        raw_sum = convolve(raw_sum, raw, modulus)
        bin_sum = convolve(bin_sum, bins, modulus // low)
        bound = sum(
            x * raw_sum[(i - r) % modulus]
            for i, x in raw_sum.items()
            for r in range(1 - order * low, order * low)
        )
        assert square(bin_sum) == equal <= bound == nearby
        assert sum(bin_sum.values()) == 85**order


def finite():
    bin_sums()
    reconstitute()
    checks = check_commutators()
    assert checks == (16388, 4097)
    table = list(read("link_counts"))
    assert table == [row for case in CASES for row in rows(*case)] and len(table) == 68
    for case, groups, hits in zip(
        CASES, [9, 2, 12, 27, 18], [85, 346, 525, 2652, 2652], strict=True
    ):
        selected = [row for row in table if row[:3] == case]
        assert len(selected) == groups
        assert sum(row[12] * row[13] * row[14] for row in selected) == hits
    assert sum(len(audited(*case)) * (case[0] + 1) for case in CASES) == 213265
    print("Splits, edges, groups", *checks, len(table))
    print(
        "Audited word/cut pairs",
        sum(len(audited(*case)) * (case[0] + 1) for case in CASES),
    )
    for row in table:
        assert row[19] * row[10] >= (row[11] * row[12] * row[13] * row[14]) ** 2


def binary_rate(binaries):
    t = F(".63225")
    w = weights(20, t)
    assert SCALE == 1 << 17 and max(w) < 998244353
    assert sum(comb(20, i) * x * x for i, x in enumerate(w)) < 998244353 * 3221225473
    value = F(5019129870125116371158438446152027, 2**129)
    if binaries:
        assert binary(20, t) == value
    assert logs(1 + (fourth_root_upper(value) + F(32, SCALE)) ** 4)[1] < F(".000011")
    return F(".000011")


def ternary_rate(binaries):
    assert (DEPTH, STORED, WIDTH, TILT, UNIT) == (23, 17, 8192, F(1295, 2048), 1 << 59)
    assert 3**DEPTH < WIDTH**3
    # Absolute complex errors in units of 1/UNIT.
    assert 2 * (1 + F(41000, UNIT)) + 2 < 5 and 5 * WIDTH < 41000
    assert 3 * 41000 * (1 + F(41000, UNIT)) ** 2 + 6 < 124000
    error = F(2, 10**11)
    assert DEPTH * ((1 - TILT) ** 64 + F(248004, UNIT) / TILT) < error
    entries = list(read("link_ternary"))
    assert len(entries) == DEPTH
    exact = exact_moments(TILT, 4, 4)
    for j, (*s, z) in enumerate(entries, 1):
        assert tuple(s) == seed(j) and 0 < z < 1 << 126 and z % 2 == 0
        if j <= 4:
            assert abs(exact[j - 1] - F(z, UNIT**2)) < F(1, 10**7)
    if binaries:
        arr = [OLD_SCALE]
        for j, (*s, z) in enumerate(orbit(7, 4), 1):
            arr = next_trit(arr, TILT)
            direct = F(primitive(convolution(arr, arr)), OLD_SCALE**4)
            assert abs(direct - F(z, UNIT**2)) < F(1, 10**7)
            assert abs(z - entries[j - 1][-1]) < UNIT**2 // 10**8
    assert 2 * 3 ** (DEPTH - 1) < 501**4
    upper = (fourth_root_upper(F(entries[-1][-1], UNIT**2)) + 501 * error) ** 4
    rate = F(ceil(logs(1 + upper)[1] * 10**8), 10**8)
    assert entries[-1][-1] == 331809851345108431085018990726954 and rate == F(
        ".00143982"
    )
    print("Ternary numerator, rate", entries[-1][-1], float(rate))
    return rate


def sixth_rate(binaries):
    # The same segmented recurrence, rounded upwards after the square
    # and again after the fourth power. Check each of the 12 laws.
    assert (SIXTH_DEPTH, NUMERATORS) == (17, range(1292, 1304))
    table = list(read("link_sixth"))
    assert len(table) == SIXTH_DEPTH * len(NUMERATORS)
    assert min(NUMERATORS) * 2 - 1 < PL * 4096 < SIG * 4096 < 2 * max(NUMERATORS) + 1
    assert 2 * 3**16 < 22**6
    error = F(2, 10**11)
    cap = F(".138")
    costs = []
    for u in NUMERATORS:
        q = F(u, 2048)
        assert SIXTH_DEPTH * ((1 - q) ** 64 + F(248004, UNIT) / q) < error
        col = [(r, x) for v, r, x in table if v == u]
        assert [r for r, x in col] == list(range(1, SIXTH_DEPTH + 1))
        assert all(0 < x < 2**126 and x % 2 == 0 for _, x in col)
        assert F(col[-1][1], UNIT**2) < cap**6
        costs.extend(kl(q + F(i, 4096), q) for i in (-1, 1))
        exact = exact_moments(q, 6, 4)
        for r, x in col[:4]:
            assert abs(exact[r - 1] - F(x, UNIT**2)) < F(1, 10**7)
        if binaries:
            # Exercise the segmented path at small depth for each law.
            small = list(orbit(7, 4, u))
            for (r, x), row in zip(col[:7], small, strict=True):
                assert row[0] == r
                assert abs(row[-1] - x) < UNIT**2 // 10**8
    rate = logs(1 + (cap + 22 * error) ** 6)[1]
    assert rate < F(".00000997") and max(costs) < F(".000000186")
    assert SIG * F(".00000997") + 6 * max(costs) < F(".0000075")
    assert F(".000011") + 4 * kl(PU, F(".6308")) < F(".00001121")
    assert 39 * F(".000128") + F(".0000075") + F(".0000005") == F(".005")
    assert 23 * F(".0001299") + F(".00001121") + F(".000001") < F(".003")
    print(
        "Sixth moment rate, full triple energy",
        float(rate),
        float(SIG * rate + 6 * max(costs)),
    )


def verify(c3, c2, last):
    # KL(p || t) is monotone on either side of t.
    def loss(t):
        return kl(PU if t < PL else PL, t)

    def odds(t, i=1):
        return logs(t / (1 - t))[i]

    def beta(t):
        assert c3 + 4 * (odds(t) - odds(TILT, 0)) < 0
        b = PU * c3 + 4 * (loss(TILT) - kl(PL if t < PL else PU, t, 0))
        assert c2 < b
        return b

    t = F(".6308")
    b = beta(t)
    kap = (4 * (DU + loss(t)) - 1 + (3 * b + c2) / 4) / 3
    assert kap < F(".933509") and PU * odds(t) < F(".488")
    assert b < F(".00093234")
    print("Sparse, cap, height", *map(float, (b, kap, PU * odds(t))))
    energy = 2 * loss(t) + (b + c2) / 4
    cost = energy * (DU - F(".879"))
    packed = (1 - DU) * (DL - F(".947"))
    gap = packed - cost
    print(
        "Second moment per bit, cost, packing, gap",
        *map(float, (energy, cost, packed, gap)),
    )
    delta = F(".000005")
    # Product of (length + 1) over at most delta*m + 2 pieces.
    print("Swap loss", float(delta * logs(1 + (DU - F(".879")) / delta)[1]))
    assert delta * logs(1 + (DU - F(".879")) / delta)[1] < gap
    assert energy < F(".000236")
    assert gap > F(".000131") > 2 * F(".000065")
    assert DU - F(".879") < 2 * (1 - DU)
    assert DL - F(".790") > 2 * (1 - DL)
    lam = F(".63225")
    assert 0 < lam < TILT and PL > t
    assert beta(lam) < F(".00091093")
    assert F(".000011") < PL * c3 - 4 * max(loss(t), loss(lam))

    def per_trit(q):
        return c3 + 4 * (loss(TILT) - kl(PL if q < PL else PU, q, 0)) / PL

    # Cumulative losses for separated trit runs. The total width is
    # bounded by half the weight when the preceding gaps are as long.
    assert max(kl(PL, lam), kl(SIG, lam)) == kl(SIG, lam)
    assert per_trit(lam) < F(".001444") and per_trit(t) < F(".001478")
    ninth = 8 * (kl(SIG, lam) + c2 / 4 + per_trit(lam) * F(".054"))
    minimum = 8 * (loss(t) + c2 / 4 + per_trit(t) * F(".082"))
    second = 2 * kl(SIG, lam) + c2 / 2 + per_trit(lam) * SIG / 2
    print("Projection rates", *map(float, (ninth, minimum, second)))
    assert max(ninth, minimum) < F(".001") and second < F(".000553")
    gain = odds(lam, 0) - odds(F(".6157"))
    gain_hi = odds(lam) - odds(F(".6157"), 0)
    base = (
        DU + loss(lam) + (DU + loss(F(".6157")) - 1) / 3 + (3 * beta(lam) + last) / 12
    )
    addr = base - gain * (SIG - PU)
    fold = (b + c2) / 2
    ex = F(".00452965") + 36 * loss(F(".5975"))
    er = 36 * loss(t)
    slope = 17 * (1 + fold) / 2 - ex + er
    assert 64 * (slope - er) * logs(3)[0] > 14 * 95 * gain_hi
    assert 0 < gain <= gain_hi and 1 < logs(3)[0] * SIG < logs(3)[1] * SIG < 2
    rank = 1 + 18 * (2 * DU - 1) + ex + slope * (logs(3)[1] * SIG - 1)
    group = (14 * (95 * addr + 4 * DU / 3) + 64 * rank) / 78
    print(
        "Price beta, fold, address, rank, grouping, price",
        *map(float, (beta(lam), fold, addr, rank, group, 3 * group / 2)),
    )


if __name__ == "__main__":
    binaries = "--binaries" in sys.argv
    finite()
    sixth_rate(binaries)
    verify(ternary_rate(binaries), binary_rate(binaries), tilted_rate(binaries))
