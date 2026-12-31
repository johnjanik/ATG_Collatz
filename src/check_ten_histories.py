"""Independent checks using Python integers. Run from the repository root."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path

from ten_intersections import read


def rates():
    nu = F(".79193428")
    lam = F(".0793")
    h = F(".94995554")
    assert F(".0137") > 2 * F(".0068")
    f = F("1e-11")
    assert (F(".0068") - F(2, 601)) / (100000 * 600 * 3) > F("1.9e-11")
    assert (2 * 10**5) ** 10 < 2**177
    assert F(9, 10) * 200 > 178
    assert nu - F(3, 4) * h - F(4, 50000) - lam > F(".00006")
    assert lam - F(".0792") == F(".0001")
    assert 9 * F(".0792") == F(".7128")
    assert F(".0001") - 179 * f > F(".00006")
    assert lam > 178 * f
    # Height and endpoint separation use log_2(3)<1.584963.
    assert 3**1000000 < 2**1584963
    assert F("2.75") - F("1.4") * F("1.584963") > F(".53105")
    assert F("1.4") * F("1.584963") - 2 < F(".219")
    assert 6**1000 < 2**2585
    assert F(4, 50000) + (1 + 48 * F("2.585")) * f < F(".0001")
    for q, b in enumerate([".5417", ".3710", ".2003", ".0296"], start=2):
        cost = F(".0001") + F(q - 1, 4) + F(b) - (q - 2) * lam
        assert nu - cost == F(".00013428")
    assert nu - F(".0001") - F(5, 4) + 4 * lam < 0
    for q, k, b, extra in [
        (2, 20, ".022", "0"),
        (4, 6, ".042", "0"),
        (2, 10, ".061", ".219"),
    ]:
        cost = F(".0001") + F(q - 1, 4) + F(b) - (q - 2) * lam
        cost += F("2.585") * F(k, 100) + F(extra)
        assert nu - cost > F(".0003")
    assert F(".885") - F(".1723") - F(3, 4) * h - F(4, 50000) > F(".00006")
    assert F(".885") + 8 * F(".1723") - F(9, 4) - F(".0001") - F(".010") > F(".0001")
    # Check primality and exact root orders for the two autocorrelations.
    p = 2013265921
    assert 44870**2 > p and all(p % i for i in range(2, 44870))
    for L in (1 << 21, 1 << 24):
        assert (p - 1) % (2 * L) == 0
        assert pow(pow(31, (p - 1) // (2 * L), p), L, p) == p - 1
    print("Checked the exponents, label budgets and replacement costs.")


def joint(data, name="joint"):
    with (data / f"ten_{name}.csv").open() as f:
        return [
            {k: v if k in ["mode", "anchors"] else int(v) for k, v in r.items()}
            for r in csv.DictReader(f)
        ]


GATE = [next(j for j in range(i + 1) if 3**j >= 1 << i) for i in range(193)]


def path(p, r):
    m, t, x = r["m"], p["t"], r["x"]
    assert x == p["xw"] + (r["v"] << t) and 2**m <= x < 2 ** (m + 1)
    a = 0
    for i in range(2 * m):
        a += x & 1
        assert a >= GATE[i + 1]
        x = (3 * x + 1) // 2 if x & 1 else x // 2
    assert a == p["r"] and x == r["Y"] and 5 * a < 7 * m
    for i in range(2 * m):
        if i < 3:
            D = 2 ** (2 * m + i + 1 - t)
            assert r[f"q{i}"] == 8 * ((x * (D // 2) - 3**a * r["v"]) % D) // D
            assert (r["bits"] >> i) & 1 == x & 1
        a += x & 1
        x = (3 * x + 1) // 2 if x & 1 else x // 2
    assert x == r["Z"] and a == p["r"] + r["a"]


def tables(data):
    pops = {(p["m"], p["prefix"]): p for p in read(data / "ten_populations.csv")}
    for (m, f), p in pops.items():
        x = p["xw"]
        for i in range(p["t"]):
            assert (x & 1) == (i not in (p["t"] - 2 - 2 * f, p["t"] - 1 - 2 * f))
            x = (3 * x + 1) // 2 if x & 1 else x // 2
        k = p["k"]
        assert 3 ** (5 * (k - 1) + 7 * m) < 2 ** (20 * m) < 3 ** (5 * k + 7 * m)
    rows = {}
    cells = Counter()
    for r in read(data / "ten_paths.csv"):
        m, f, v = r["m"], r["prefix"], r["v"]
        assert (m, f, v) not in rows
        path(pops[m, f], r)
        rows[m, f, v] = r
        cells[m, f, r["q2"], r["bits"] >> 2] += 1
    deg = read(data / "ten_degrees.csv")
    assert len(deg) == sum(n for (*_, q, b), n in cells.items() if q == 3 and b == 1)
    for d in deg:
        assert d["a"] == rows[d["m"], d["prefix"], d["v"]]["a"]
        for k, c in (("new", "half"), ("allnew", "broad")):
            assert bool(d[c]) == all(
                2 * d[k + str(i)] >= d["degree" + str(i)] > 0 for i in (1, 2)
            )
        assert d["half"] <= d["broad"]
    all_cells = read(data / "ten_cells.csv")
    hist = read(data / "ten_gap_weights.csv")
    for r in read(data / "ten_states.csv"):
        m, j = r["m"], r["j"]
        c = [x for x in all_cells if (x["m"], x["j"]) == (m, j)]
        g = [x for x in hist if (x["m"], x["j"]) == (m, j)]
        assert len(c) == 16 and len(g) == 8
        assert sum(x["rows"] for x in c) == r["rows"]
        assert sum(x["odd"] for x in c) == r["odd"]
        if j == 0:
            assert r["rows"] == sum(pops[m, f]["rows"] for f in (0, 1))
        if j == 2:
            for x in c:
                assert cells[m, x["prefix"], x["q"], 1] == x["odd"]
                assert cells[m, x["prefix"], x["q"], 0] == x["rows"] - x["odd"]
        assert sum(x["pairs"] * x["scale"] for x in c) == r["offdiag"]
        assert (
            sum(x["total_scaled_weight"] for x in g)
            == r["positive"] + r["negative"]
            == r["offdiag"]
        )
        assert sum(x["gaps"] for x in g) == 2 ** (m // 4) - 1
        for a, b in (
            ("arcs_plus", "unmatched_plus"),
            ("arcs_minus", "unmatched_minus"),
        ):
            assert r[a] - r[b] == r["groups"] * 16
        assert (
            r["cut"] + r["fail1"] + r["fail2"] + r["fail3"] + r["pass"]
            == 16 * r["groups"]
        )
    for n in ("joint", "half", "broad"):
        for r in joint(data, n):
            m, f = r["m"], r["prefix"]
            assert 0 <= r["ten"] <= r["pairs"]
            assert (r["ten"] > 0) == (r["maximum"] >= 10)
            if not r["maximum"]:
                continue
            y, z = r["y1"], r["y2"]
            assert y != z and (m, f, y) in rows
            assert rows[m, f, z]["q2"] == 3 and rows[m, f, z]["bits"] == 7
            v = set(map(int, r["anchors"].split()))
            assert len(v) == min(10, r["maximum"]) and y not in v and z not in v
            for x in v:
                a = rows[m, f, x]
                assert a["q2"] == 3 and a["bits"] == 7
                if r["mode"] != "all":
                    assert a["a"] >= pops[m, f]["k"]
                if r["mode"] == "fixed":
                    assert a["a"] == r["weight"]
    print("Verified", len(rows), "saved trajectories and", len(deg), "anchor records.")


def forecasts(data):
    e = read(data / "ten_events.csv")
    s = read(data / "ten_states.csv")
    J = joint(data)
    totals = Counter()
    for r in e:
        totals[r["j"], r["color"]] += r["edges"]
    for r in read(data / "ten_transitions.csv"):
        if 4 <= r["before"] <= 6 and r["after"] == 7:
            assert (
                next(
                    x["edges"]
                    for x in e
                    if all(x[k] == r[k] for k in ("m", "prefix", "j"))
                    and x["color"] == r["before"] - 3
                )
                == r["edges"]
            )
    assert len(s) == 9 and len(e) == 36 and len(J) == 54
    f = [
        all(9 * r["rows"] <= 20 * r["odd"] <= 11 * r["rows"] for r in s)
        and all(
            sum(x["high"] for x in e if x["m"] == m and x["color"] == x["j"] == 1) >= 10
            for m in [76, 80, 84]
        ),
        all(
            totals[j, 1] >= 100 and totals[j, 1] > totals[j, 2] + totals[j, 3]
            for j in [1, 2]
        ),
        any(r["ten"] for r in J if r["mode"] == "all" and r["m"] == 84),
        not any(r["ten"] for r in J if r["mode"] == "fixed"),
        any(r["maximum"] >= 2 for r in J if r["mode"] == "high" and r["m"] == 84),
    ]
    assert sum(r["ten"] for r in J if r["m"] == 84 and r["mode"] == "all") == 13
    assert [
        (r["prefix"], r["color"])
        for r in J
        if r["m"] == 84 and r["mode"] == "all" and r["ten"]
    ] == [(1, 1)]
    assert [
        max(r["maximum"] for r in J if r["m"] == 84 and r["mode"] == mode)
        for mode in ("all", "high", "fixed")
    ] == [12, 4, 4]
    print("Forecasts:", f, totals)
    assert all(f)


def controls(data):
    for name, maxima, fixed_pairs in [
        ("joint", [398, 41, 17], 6026),
        ("broad", [100, 14, 6], 0),
        ("half", [68, 12, 5], 0),
    ]:
        r = joint(data, name)
        assert len(r) == 18
        assert [
            max(x["maximum"] for x in r if x["mode"] == mode)
            for mode in ("all", "high", "fixed")
        ] == maxima
        assert sum(x["ten"] for x in r if x["mode"] == "fixed") == fixed_pairs
        if name == "joint":
            assert [
                (x["prefix"], x["color"])
                for x in r
                if x["mode"] == "fixed" and x["ten"]
            ] == [(1, 1)]
        if name == "half":
            assert sum(x["ten"] for x in r if x["mode"] == "high") == 77
    print("Verified the three exploratory maxima and counts.")


def coverage(data):
    degrees = {
        (r["prefix"], r["v"]): r
        for r in read(data / "ten_degrees.csv")
        if r["a"] >= 108
    }
    rows = read(data / "ten_coverage.csv")
    assert len(rows) == 3 * len(degrees) == 1158
    by_anchor = defaultdict(dict)
    for r in rows:
        key = r["prefix"], r["v"]
        by_anchor[key][r["color"]] = r
        assert r["a"] == degrees[key]["a"] and r["m"] == 96
        assert 0 <= r["extend"] <= r["lists"] == r["first"] * r["second"]
    for k, d in degrees.items():
        subset = by_anchor[k]
        assert set(subset) == {1, 2, 3}
        assert sum(r["first"] for r in subset.values()) == d["new1"]
        assert sum(r["second"] for r in subset.values()) == d["new2"]
    incidence = [r for r in rows if r["color"] == 1]
    assert all(r["lists"] for r in incidence)
    assert sum(r["extend"] > 0 for r in incidence) == 187
    assert (
        sum(r["extend"] for r in incidence),
        sum(r["lists"] for r in incidence),
    ) == (62825, 410695901)
    assert max(F(r["extend"], r["lists"]) for r in incidence) == F(1579, 1151201)
    assert not any(r["extend"] for r in rows if r["color"] != 1)
    assert sum(r["lists"] for r in rows if r["color"] == 3) == 3920215
    assert not any(r["lists"] for r in rows if r["color"] == 2)
    print("Checked list counts against all high-anchor degrees.")


def band(x, divisor=1):
    # Subdivision number in the lower-open dyadic band containing x.
    e = ((x - 1) // divisor).bit_length()
    return 2 * e + int(4 * x > 3 * (divisor << e))


def witness(data):
    # Independent matching check. Enumerate the whole arithmetic progression
    # of every requested rectangle, using Python integers for all rotations.
    B = defaultdict(list)
    for b in read(data / "ten_blocks.csv"):
        B[b["j"], b["group"]].append(b)
    tests = read(data / "ten_tests.csv")
    mass = {r["j"]: r["offdiag"] for r in read(data / "ten_states.csv")}
    rows = read(data / "ten_witness.csv")
    assert len(rows) == 17 and len(tests) == len(B) == 68
    pathmap = {r["v"]: r for r in read(data / "ten_paths.csv") if r["prefix"] == 1}
    for r in rows:
        assert all(r[k] == pathmap[r["v"]][k] for k in ["x", "Y", "Z"])
        assert pathmap[r["v"]]["a"] == 108
        assert r["g"] == abs(r["v"] - 22843468) and r["h"] == abs(r["v"] - 25215463)
        for j, g, c in [(0, r["g"], 4), (1, r["g"], 7), (1, r["h"], 4), (2, r["h"], 7)]:
            assert any((x["j"], x["gap"], x["code"]) == (j, g, c) for x in tests)
    L = 1 << 24
    for s in tests:
        j, g = s["j"], s["gap"]
        denom = 1 << (121 + j)
        power = pow(3, 130, denom)
        h = 3**j

        def key(d, power=power, denom=denom, h=h, j=j):
            z = power * d % denom
            k = (z + denom // 4) // (denom // 2)
            offset = z - k * (denom // 2)
            x = denom - abs(offset) * 8 * h
            if x <= 0:
                return None
            val = 8 * x if not j else 2 * (x + max(0, x - denom // 2))
            return (
                (band(L - d), offset < 0, band(x, 8 * h), band(val, 8 * h)),
                k % 2,
                offset,
            )

        unit = g
        for q in [2, 3]:
            while unit % q == 0:
                unit //= q
        A = g // unit
        assert A**50 <= 2 ** (9 * 96)
        target, side, _ = key(g)
        assert not side
        ordered = [[], []]
        # The unit residue modulo 36 already fixes coprimality to 6.
        for d in range(g % (36 * A), L, 36 * A):
            if band(L - d) != target[0]:
                continue
            item = key(d)
            if item and item[0] == target:
                ordered[item[1]].append((item[2], d))
        for l in ordered:
            l.sort()
        start = next(i for i, (_, d) in enumerate(ordered[0]) if d == g) // 16 * 16
        b = B[j, s["group"]]
        assert len(b) == 32
        for x in b:
            assert ordered[x["side"]][start + x["rank"]][1] == x["gap"]
        pos = sum(
            x["weight"]
            for x in b
            if not x["side"] and x["gap"] ** 1000 > 2 ** (71 * 96)
        )
        neg = sum(x["weight"] for x in b if x["side"])
        w = next(x["weight"] for x in b if x["gap"] == g)
        assert (pos, neg, w) == (s["P"], s["N"], s["w"])
        assert w > 0 and g**1000 > 2 ** (71 * 96)
        if s["code"] == 4:
            assert pos < neg
        else:
            assert (
                s["code"] == 7
                and 999 * pos > 1001 * neg
                and 1000 * w * L >= mass[j]
                and 1000 * neg < 997 * 16 * w
            )
    print("Checked both matching lists and all comparisons for the 17-anchor witness.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rates()
    tables(Path("data"))
    forecasts(Path("data"))
    tables(Path("data/ten96"))
    controls(Path("data/ten96"))
    coverage(Path("data/ten96"))
    witness(Path("data/ten96"))
