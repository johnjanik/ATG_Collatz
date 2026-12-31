"""Rational enclosures of the analytic margins and recomputation of the tables."""

import csv
from fractions import Fraction as F
from math import comb
from pathlib import Path

from check_partner_coverage import log_bounds
from four_block import continuations, future_threshold
from sparse_occupancy import LENGTHS, cuts, forecast

DATA = Path("data/sparse-occupancy")
ln2 = log_bounds(F(2))


def cost(p):
    """Lower bound on 1-h(p). The numerator is negative."""
    return 1 + (p * log_bounds(p)[0] + (1 - p) * log_bounds(1 - p)[0]) / ln2[0]


def margins():
    # All rates below are rounded against the desired inequalities.
    a = F("1.584962501")
    assert log_bounds(F(3))[1] / ln2[0] < a
    assert 2**1584962 < 3**1000000 < 2**1584963
    p = 1 / a
    theta = 2 * p - F(".7")
    d = F(".075")
    t = 1 - d
    nu = F(".79193428")
    H = F(".00032")
    L = F(".0039")
    assert 1 - cost(p) < F(".94995554")
    margin = nu - F(".75") * F(".94995554")
    assert margin == F(".079467625")
    assert margin - F(".07910") - H > F(".0000476")
    assert margin - F(".07945") > F(".0000176")
    assert F("1.4") * a - 2 < F(".218949")
    # The maximum prefix cost is at the largest cut, by the derivative test.
    for q, R, mult, bound in [
        (F(".509"), 2 * p, 2, F(".79040")),
        (F(".5435"), F("3.781051") * p, 4, F(".79105")),
    ]:
        ratio = q + (R - mult * q) / t
        assert q < ratio < 1 and R > mult * q
        assert (
            -1
            - (q * log_bounds(ratio)[1] + (1 - q) * log_bounds(1 - ratio)[1]) / ln2[1]
            > 0
        )
        assert 1 - t * cost(ratio) < bound
    assert nu - F(".79040") > F(".00153")
    assert nu - F(".79105") - H > F(".00056")
    assert cost(F(".509")) > F(".000233")
    assert cost(theta) > F(".0110695")
    assert d * (cost(theta) - F(".011")) > F(".0000052")
    assert d * F(".00022") > F("5e-8")

    def free(q, h):
        x = (q * d - h) / (d - h)
        assert F(1, 2) < x < q
        return cost(x) * (1 - h / d)

    for q, c, unit, low, save in [
        (F(".5435"), F(".00496"), F("1.0049"), F(".07910"), F(".0000066")),
        (F(".561"), F(".01006"), F("1.01"), F(".07945"), F(".0000127")),
    ]:
        assert min(cost(p) - H / d, free(q, H)) > c
        assert low * (1 - unit * (1 - c)) > save
        assert low - d - H > save
    assert min(cost(p) - H / d, free(F(".5435"), H)) > F(".004964")
    assert d * (F(".00496") - F(".0049")) == F(".0000045")
    assert free(F(".561"), L) > F(".0037")
    low = F(".07945")
    unit = F("1.0009")
    assert low - d - L > F(".000008")
    assert low * (1 - unit * (1 - cost(p))) - L > F(".000008")
    assert low * (1 - unit * (1 - F(".0037"))) > F(".000008")
    assert 2 * theta > 2 * F(".56157") + F(64, 50000) * (1 - F(".56157"))
    assert H * cost(F(".56157")) > F("3.509e-6")
    assert L * cost(theta) > F(".00004317")
    assert F(".00004317") - F(".000043") == F("1.7e-7")
    assert F("3.509e-6") - F("3.50e-6") == F("9e-9")
    assert F("3.509e-6") - F("3.35e-6") == F("1.59e-7")

    # Corollary 9 allows centers chosen separately for each list.
    assert F(".0000066") - F(".000002") == F(".0000046") > F(".0000045")
    assert F(".0000127") - F(".000012") == F("7e-7")
    assert F(".000015") - F(".0000127") == F(".0000023") < F("3.35e-6")
    assert F(".000015") + F(".000035") - F(".000008") == F(".000042") < F(".000043")

    # Proposition 10 needs a lower bound on the entropy of two word classes.
    def entropy_lower(x):
        return -(x * log_bounds(x)[1] + (1 - x) * log_bounds(1 - x)[1]) / ln2[1]

    upper_p = ln2[1] / log_bounds(F(3))[0]
    assert upper_p < F(".630929754")
    upper_p = F(".630929754")
    assert F(".75") * entropy_lower(upper_p) > F(".71246")
    assert F(".25") * entropy_lower(F("1.22") * upper_p) > F(".19461")
    assert 1 - cost(F("1.4") - F("1.055") * upper_p) + F(".055") < F(".89013")
    assert F(".71246") + F(".19461") > F(".89013")
    assert F(".19461") - L > F(".10") + F(".085")
    assert F(".71246") + F(".085") > F(".7974")
    assert F(".10") > F("1.01") * F(".085")
    print("All exponent margins checked by rational bounds.")


def read(name):
    with (DATA / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def counts():
    pops = [{k: int(v) for k, v in row.items()} for row in read("populations")]
    with open("data/four_block_shells.csv") as f:
        prior = {int(x["m"]): x for x in csv.DictReader(f)}
    assert tuple(p["m"] for p in pops) == LENGTHS
    for p in pops:
        m = p["m"]
        if m in prior:
            assert (p["N"], p["B"]) == (
                int(prior[m]["low2"]),
                int(prior[m]["low_heavy"]),
            )
        assert p["prefixes"] == continuations(3 * m // 4)
        k = future_threshold(m)
        assert k == cuts(m)[1] == p["k"]
        assert p["bin_den"] == 2 ** (2 * m)
        assert p["bin_num"] == sum(comb(2 * m, i) for i in range(k, 2 * m + 1))
        assert p["N"] >= p["sparse"] >= p["sparse_band"] >= p["sparse_band_high"] > 0
        assert p["B"] >= p["sparse_high"] >= p["sparse_band_high"]
        assert p["sparse"] - p["sparse_high"] <= p["N"] - p["B"]
        assert p["N"] * (1 << m) <= p["sumY"] < 2**128 and 0 < p["sumZ"] < 2**128
    pairs = [
        {
            k: int(v) if k in ("m", "pairs", "hits", "weight_num", "weight_den") else v
            for k, v in row.items()
        }
        for row in read("pairs")
    ]
    idx = {(x["m"], x["part"], x["cut"]): x for x in pairs}
    assert len(idx) == len(pairs) == 24
    for (m, p, c), x in idx.items():
        a, b, z, w = (x[t] for t in ("pairs", "hits", "weight_num", "weight_den"))
        assert 0 <= b <= a and w == (m // 2) ** 8 and a * w <= 16 * z <= 16 * a * w
        assert x["expected_weight"] == format(z / w, ".7f")
        assert x["expected_fair"] == format(a / 16, ".4f")
        for col in ("pairs", "hits", "weight_num"):
            assert (
                idx[m, "all", c][col] >= x[col]
                and idx[m, p, "all"][col]
                >= idx[m, p, "gap"][col]
                >= idx[m, p, "unit"][col]
            )
    assert forecast(pops, pairs) == [
        {"id": int(x["id"]), "result": x["result"]} for x in read("forecasts")
    ]
    print("All tables and six decisions checked.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    margins()
    counts()
