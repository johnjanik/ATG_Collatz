"""Verify the new tables and proof constants with Python integer arithmetic."""

import csv
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path


def read(name):
    with open(name + ".csv") as src:
        return [
            {k: (int(x, 16) if k.endswith("_hex") else int(x)) for k, x in row.items()}
            for row in csv.DictReader(src)
        ]


def constants():
    # 1/alpha is the first-word lower density. h(q) decreases above 1/2.
    q = F("0.6309297535")

    def bounds(y):
        # Natural logarithm by the atanh expansion, positive arguments >=1.
        y = F(y)
        u = (y - 1) / (y + 1)
        assert 0 <= u < 1
        l = 2 * sum(u**k / k for k in range(1, 65, 2))
        return l, l + 2 * u**65 / (65 * (1 - u * u))

    assert q * bounds(3)[1] < bounds(2)[0]
    assert (
        q * bounds(1 / q)[1] + (1 - q) * bounds(1 / (1 - q))[1]
        < F(".94995554") * bounds(2)[0]
    )
    assert F("2.75") - F("1.4") * bounds(3)[1] / bounds(2)[0] > F(".53105")
    assert F(".0137") * 730 / 100000 > F(".0001")
    assert F(".0001") - F(".0146") / 293 > F(".00005")
    assert F(".79193428") - F(".75") * F(".94995554") - 3 * F(730, 50000) - F(
        ".0315"
    ) > F(".00416")
    assert 10000**100 < 2**1329
    assert F(".0315") - 4 * F(".00012") * F("13.29") > F(".02512")
    assert 4 * F(".008") - F(".0315") == F(".0005")
    assert F(".073") - 9 * F(".008") == F(".001")
    assert F(".073") - F(".07085") == F(".00215")
    assert F(".0793") - F(32, 50000) * F("13.29") * 5 / 4 > F(".0686")
    assert F(".073") - 9 * F(".0025") == F(".0505")
    assert 32 * F(".0025") - F(".0793") == F(".0007")
    assert F(".75") * F(".94995554") + F(4, 50000) + F(".0793") < F(
        ".79193428"
    ) - F(".00006")
    assert 9 * F(".0686") == F(".6174")
    # The proof uses asymptotic project lemmas separately.
    print("Rational bounds checked.")


def run(m, x):
    y = x
    W = 0
    for j in range(2 * m):
        W += y & 1
        y = (3 * y + 1) // 2 if y % 2 else y // 2
        if 3**W < 2 ** (j + 1):
            return None
    if 5 * W >= 7 * m:
        return None
    t = 3 * m // 4
    a = c = 0
    Y = y
    cuts = []
    for i in range(2 * m):
        D = 1 << (2 * m + i + 1 - t)
        q = (8 * ((y * (D // 2) - 3 ** (W + a) * (x >> t)) % D)) // D
        cuts.append((W, a, c, q, y % 2))
        if 20 * a >= 11 * i:
            c += 1
        a += y % 2
        y = (3 * y + 1) // 2 if y % 2 else y // 2
    return Y, y, int(3 ** (5 * a + 7 * m) > 2 ** (20 * m)), cuts


def tables(root=None):
    R = read("runs")
    C = read("controls")
    E = read("examples")
    assert len(R) == 56 and len(C) == 7
    log = Path("census.txt").read_text().splitlines()
    for j, d in enumerate(C):
        m = d["m"]
        assert m == 18 + 2 * j
        k = [21, 23, 25, 27, 30, 32, 34][j]
        assert 3 ** (5 * (k - 1) + 7 * m) < 2 ** (20 * m) < 3 ** (5 * k + 7 * m)
        tokens = log[j].split()
        assert int(tokens[0]) == m and int(tokens[2]) == d["N"]
        assert int(tokens[-3]) ** 625 * 2 ** (4 * m) < d["N"] ** 625
        selected = [r for r in R if r["m"] == m]
        assert len(selected) == 8
        for r in selected:
            assert (r["N"], r["high"]) == (d["N"], d["high"])
            assert r["longest"] <= 1 and r["at_least_2"] == 0
            if r["min_neighbors"] == 2:
                assert r["at_least_1"] == 0
            if r["min_state"] == 20 and r["min_neighbors"] == 1:
                assert (
                    r["at_least_1"] == d["single"]
                    and r["at_least_2"] == d["skew_switch_odd"]
                )
        if root:
            with (root / "data/sparse_parity_populations.csv").open() as f:
                a = next(
                    r
                    for r in csv.DictReader(f)
                    if int(r["m"]) == m and r["kind"] == "shell"
                )
            for name in ["sum_start_hex", "sum_Y_hex", "sum_Z_hex"]:
                assert d[name] == int(a[name], 16)
        for r in [x for x in E if x["m"] == m]:
            x = r["x"]
            Y, Z, high, cuts = run(m, x)
            assert high and (Y, Z) == (r["Y"], r["Z"])
            w, a, c, q, b = cuts[r["i"]]
            assert (r["u"], r["bin"], 1) == (w, q, b) and 20 * a >= 11 * r["i"]
            t = 3 * m // 4
            partners = []
            for v in range(1 << (m - t), 2 << (m - t)):
                y = (x % (1 << t)) + (v << t)
                p = run(m, y)
                if y != x and p and p[3][r["i"]] == (w, a, c, q, b):
                    partners.append((y, *p[:3]))
            assert (
                r["companion"],
                r["other_Y"],
                r["other_Z"],
                r["other_high"],
            ) in partners
            assert len(partners) == 1
        for x, i, votes, neighbors in [
            (1447025919, 55, [(50, 90), (38, 63)], [1694489855, 1694489855]),
            (1506507375, 19, [(2809, 5458), (2368, 4670)], [1602976367, 1422621295]),
        ]:
            if m == 30:
                pair = [r for r in E if r["x"] == x and i <= r["i"] <= i + 1]
                assert [r["i"] for r in pair] == [i, i + 1]
                assert [(r["odds"], r["votes"]) for r in pair] == votes
                assert [r["companion"] for r in pair] == neighbors
        counts = Counter(
            x["x"] for x in E if x["m"] == m and 20 * x["odds"] > 11 * x["votes"]
        )
        assert len(counts) == d["single"]
        assert sum(a >= 2 for a in counts.values()) == d["twice_any_spacing"]
    assert sum(d["high"] for d in C) == 444333
    assert sum(d["skew_odd"] for d in C) == 28536
    assert sum(d["skew_neighbors_odd"] for d in C) == 6
    assert sum(d["skew_switch_odd"] for d in C) == 0
    assert sum(d["switch_odd"] for d in C) == 10801
    assert sum(d["majority_switch_odd"] for d in C) == 2976
    assert max(F(d["max_num"], d["max_den"]) for d in C) == F(2368, 4670)
    print("Tables, cutoff integers, and exact lifts of every listed example checked.")
    if root:
        print("All seven endpoint and start sums agree with the earlier project.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    constants()
    tables(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
