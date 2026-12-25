"""Directed checks for the bin population bounds. No optimization library needed."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from math import isqrt

from bin_orders import RATES, SCALE, TARGETS
from bin_pairs import CASES, verify
from check_increments import read
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs

RHO = PU * logs(SIG / (1 - SIG))[1]
LOW, HIGH, SLOPE = F("15.23"), F("18.982"), F("29.2")
VERTICES = [(HIGH, 0), (LOW, (HIGH - LOW) / SLOPE), (LOW, F(".13"))]


def parameters():
    low, high = logs(3)
    assert PL < 1 / high < 1 / low < PU
    assert DL < entropy(PU, 1) < entropy(PL, 0) < DU
    h0 = entropy(SIG, 1)
    x = high * SIG - 1
    assert h0 > F(".945") and 0 < x < F(".0081")
    assert 1 + x - h0 < F(".062083") < 1 / F("16.1")
    assert F("19.98") < 1 / (1 - DL) < 1 / (1 - DU) < 20
    assert h0 / (1 + x - h0) > LOW > sum(high**j for j in range(1, 5))
    assert HIGH < DL / (1 - DL) < DU / (1 - DU) < 19
    assert (DU + RHO) / (1 - DU) < SLOPE
    slope = PL * logs(PL / (1 - PL))[0]
    assert VERTICES[1][1] < F(".13")
    assert x / (1 - DU + (1 + slope) * x) < F(".13")
    assert 20 * (1 - DU) > 1
    assert 2 * kl(PU, F(".6308")) < F(".00000011")
    assert 7 * F(".00014") + 19 * F(".000001") < F(".001")
    assert 7 * F(".00014") + F(".00000011") + F(".000015") + F(".000001") < F(".001")
    assert 2 * F(".000015") - RATES[2, 63080] == F(".000019")


@cache
def option(order, u):
    tilt = F(u, 100000)
    assert F(1, 2) <= tilt < 1
    lo, hi = logs(tilt / (1 - tilt))
    c = F(1, order) if order else 0
    pressure = RATES[order, u] if order else 0
    factor = 2 if order else 1
    a = factor * (1 + logs(1 - tilt)[0] + PL * lo) - pressure * c - (1 - DL)
    return c, factor * PL * lo, factor * PU * hi, a


def schedules():
    inputs = defaultdict(list)
    for flag, pct, budget, n, *row in read("bin_orders"):
        inputs[(flag, pct, budget), n].append(row)
    assert set(inputs) == {(key, n) for key in TARGETS for n in range(5, 20)}
    for key, target in TARGETS.items():
        flag, pct, budget = key
        w = F(pct, 100)
        savings = []
        for n in range(5, 20):
            rows = inputs[key, n]
            gamma = F(rows[0][0], SCALE)
            counts = [[0, 0] for _ in range(n + 1)]
            c, tl, tu, a = ([0] * (n + 1) for _ in range(4))
            for g, i, src, mass, order, u in rows:
                assert F(g, SCALE) == gamma >= 0 and 0 <= i <= n and mass > 0
                assert src in (0, 1) and (src or not order)
                counts[i][src] += mass
                for arr, q in zip((c, tl, tu, a), option(order, u), strict=True):
                    arr[i] += q * F(mass, SCALE)
            assert all(row == [SCALE * (1 - w), SCALE * w] for row in counts)
            assert sum(c) <= w * budget / 100
            # Reduce a_i to its rational lower endpoint throughout the proof.
            assert a[n - 1] <= gamma
            assert all(
                tl[i - 1] - tu[i] - c[i] + a[i] >= gamma for i in range(1, n + 1)
            )
            savings.extend(
                sum(a) + gamma * (height - n) + y * (tl[n] + c[n] - a[n] - RHO)
                for height, y in (VERTICES[:1] if flag else VERTICES)
            )
        assert min(savings) > w * (1 - target)
        print("Minimum, pair %, budget %", key, "cost per pair share <", float(target))


def orientation():
    assert PL * logs(F(6308, 3692))[0] > F(".487")
    for q, cap, uniform, minimum in [
        (90, ".075", ".907", ".875"),
        (100, ".080", ".916", ".890"),
        (200, ".085", ".926", ".913"),
        (300, ".090", ".930", ".922"),
        (500, ".095", ".933", ".928"),
    ]:
        u = F(cap) + (1 - F(cap)) / q
        # Upper bound the square root and take the tangent at the rounded ratio.
        a = F(isqrt(int(u * 10**24)) + 1, 10**12)
        assert a * a >= u
        r = (2 * PL - 1) / a
        psi = 1 - entropy((1 + r) / 2, 0)
        lo, hi = logs((1 + r) / (1 - r))
        assert PL * lo / a > RHO and PU * hi / a < q * F(".487")
        for t, threshold in [("16.1", uniform), ("19.98", minimum)]:
            assert (q - 1) * F(".933509") - (q - 9) * F(threshold) < (
                F(t) - F(4, 3)
            ) * (psi - (1 - DL))


def rectangles():
    s = F(".00012515")
    assert (9 - F("1.01")) * s < F(".001")
    assert 2 * (PL * F(".002")) ** 2 * logs(F(27, 10))[0] > s / 100
    assert DL - F(".051") / 3 - F(".002") > F(".92")
    assert F(".002") < F(".004") * (F(".92") - s)
    assert RHO < F(".51")
    assert DL - F(".004") * F(".51") > F(".947") and DL > F(".949")
    length = F(".4")
    assert length * s < F(".05") / 3
    degree = length * F("1.896") - F(".03")
    keys = length * F("2.004")
    assert degree == F(".7284") and keys == F(".8016")
    load = 9 * degree - 8 * keys
    assert load == F(".1428") and keys - load == F(".6588")
    assert 9 * kl(PL, F(".6315")) < F(".00000908")
    assert (7 + keys - load) * s + F(".00004011") < F(".001")
    assert 2 * F(".000040") - RATES[2, 63080] == F(".000069")
    assert (keys - load) * s + F(".000905") + F(".00000908") < F(".001")
    assert 2 * F(".000905") - RATES[9, 63150] == F(".00008814")
    assert F(".00099") + F(".00000908") < F(".001")
    assert 2 * F(".00099") - RATES[9, 63150] == F(".00025814")
    assert F(".001") - F(".6588") * s + F(".000004") > F(".000921")
    assert 19 * F(".000004") + 8 * F(".0001") + F(".6588") * s < F(".001")


def columns():
    # Logarithms for the two orientations of a column, base two.
    for a, distance, penalties in [
        ("1.3684", ".493", {1: ".111", 7: ".281", 9: ".912"}),
        ("1.4237", ".500", {1: ".155", 7: ".357", 9: "1.140"}),
    ]:
        tilt = F(a)
        rate = logs(tilt)[0]
        values = {r: logs(tilt**r + tilt ** (-r)) for r in range(1, 10, 2)}
        lo = (values[5][0] - values[3][1]) / 16
        hi = (values[5][1] - values[3][0]) / 16
        for r, penalty in penalties.items():
            slope = hi if r < 3 else lo
            assert values[3][0] + slope * (r * r - 9) - values[r][1] > F(penalty)

        def cost(sigma, values=values, hi=hi, distance=distance, rate=rate):
            return (
                values[3][1]
                + hi * (72 - 144 * F(distance))
                - 9 * (2 * sigma - 1) * rate
            )

        if distance == ".493":
            assert 144 * lo > F("6.856") and 144 * hi < F("6.857")
            assert cost(PL) < F(".543590")
            assert cost(PL) + 8 * (1 - DL) - DL < -F(".006")
            assert F(".006") - F(".8016") * F(".00012515") > F(".00589")
        else:
            assert cost(PL) < F(".491445")
            assert cost(PL) + 8 * (1 - DL) - DL < -F(".05815")
            assert cost(SIG) + 8 * SIG * logs(3)[1] - 9 * entropy(SIG, 1) < -F(".00435")


def examples():
    rows = list(read("bin_pairs"))
    assert [row[:7] for row in rows] == CASES
    for case, row in zip(CASES, rows, strict=True):
        # The full 1.4 million tuple row is recomputed by reproduce-bins.
        if case != (22, 14, 10, 5, -1, 17, 9):
            assert verify(case) == row
    assert rows[6][8:] == (32, 565, 1424566, 1424119, 227, 3, 674, 220, 220)
    assert rows[5][8:] == (32, 565, 4716, 1137, 752, 28, 4331, 552, 60)
    print("Bin populations and shared arithmetic patterns verified")


if __name__ == "__main__":
    parameters()
    schedules()
    orientation()
    rectangles()
    columns()
    examples()
