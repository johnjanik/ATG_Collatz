"""Check the saved recurrence data, program constants and analytic margins."""

import csv
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

from check_partner_coverage import log_bounds
from sixteen_summary import FULL, NWIN, SHELLS, forecasts, profiles, summarize
from ten_intersections import read


def rates():
    # Hoeffding in natural logs, converted using ln 2 < .7
    alpha = F("1.584962")
    assert 2**1584962 < 3**1000000 < 2**1584963
    assert log_bounds(F(2))[1] < F(".7")
    c = F("1e-7")
    assert F(".75") - (1 - alpha * F(".49")) * F("3.25") > F(".024")
    assert F("1.25") / 18 < F(".075")
    assert F("1.075") / 18 > F(".0375")
    assert 18 + 27 == 45 and F(2, 27) < F(".075")
    assert 2 * F(".01") ** 2 * F(".0375") > F(".7") * 45 * c
    assert F(".75") - (1 - alpha * F(".49")) * F("1.25") - F(".075") > 18 * c
    assert 2 * F(".05") ** 2 * F(".0003") > F(".7") * 19 * c
    # Concentrate the marks in each full window.
    w = F(".001")
    R = F("1.405e-7")
    p = F("1.527")
    rate = (
        F(".561") * log_bounds(1 + w)[0]
        + (R * 50000) * log_bounds(1 - p * w)[0]
        - log_bounds(1 + F(".55") * w)[1]
    )
    assert rate > F("3.8e-12") * 50000 * F(".7")
    assert (
        2 * (2 / F("1.584963") - F(".7") - F(".55"))
        > F(".45") / 50000 + F(".022") + 194 * F(".439") / 50000
    )
    assert R - F("9.1e-8") - F(1, 50000 * 601) > 300 * 3 * F("1.8e-11")
    assert 195 == 3 * 65
    # Spacing and the two collision exponents.
    assert F(".75") - F(".74") - F(1, 50000) > F(".009")
    margin = F(".79193428") - F(".75") * F(".94995554")
    assert margin - F(".07945") == F(".000017625")
    assert margin - F(".07946") > F(".0000076")
    assert F(".07946") - 16 * F(1, 50000) + F("3.44e-6") > F(".079143")
    for p, length, lower, target, saving in [
        (F(".55"), 15, "2.1676e-6", "2.16e-6", "7.6e-9"),
        (F(".561"), 16, "3.4442e-6", "3.44e-6", "4.2e-9"),
    ]:
        loss = (
            1
            + (p * log_bounds(p)[0] + (1 - p) * log_bounds(1 - p)[0])
            / log_bounds(F(2))[0]
        )
        assert F(length, 50000) * loss > F(lower)
        assert F(lower) - F(target) >= F(saving)
    # The same 195 words, pool positions and terminal weight.
    # h(q) <= q log2(e/q), with e < 3 and 3/q < 2^22.
    q = F("9e-7")
    assert 3 < q * 2**22 and q == 50000 * F("1.8e-11")
    pool = 22 * q
    assert p == F(".561")
    assert F(195, 50000) * (loss - pool) > F(".00004189")
    assert F(".00004189") - F(".00004186") == F("3e-8")
    assert F(".07946") + F(".00004186") > F(".07945")
    assert F(".00004186") > F(".00004185")
    # Complete lists. All second anchors and all partners are distinct.
    assert F(65, 50000) * pool < F(".000000026")
    assert margin - F(".0794") - F(".000000026") > F(".000067")
    assert (10**5) ** 500 * 2**590 < 2 ** (178 * 50)
    for windows in (16, 65):
        total = F(windows, 50000)
        positions = windows * F("1.8e-11")
        assert F("1.18") * positions < F("1e-8")
        assert 178 * positions < F("2.083e-7")
        assert F(".0794") - 3 * total > F(".00001")
        assert F(".07930") - 2 * total >= F(".0767")
        assert F(".75") + F(".0767") - F(".218949") > F(".60775")
        assert F(".0794") - F(".07930") - F(".00009") > 178 * positions
    print("Analytic margins certified with rational enclosures.")


def check(root, m):
    folder = root / str(m)
    pop = read(folder / "population.csv")
    states = read(folder / "states.csv")
    rows = profiles(folder)
    marked = Counter()
    maj = Counter()
    first = {}
    for s in states:
        j = s["j"]
        assert s["m"] == m and s["i"] == 2 * m * j // NWIN
        assert s["z0"] >= s["z1"] >= s["marked"]
        assert 0 <= s["odd0"] <= s["z0"] and 0 <= s["odd1"] <= s["z1"]
        key = (j, s["a"])
        assert first.setdefault(key, (s["z0"], s["odd0"])) == (s["z0"], s["odd0"])
        assert all(
            s[k] % 2 == 0 for k in ["edges0", "edges1", "edges2", "edges3", "other"]
        )
        assert (
            sum(s[k] for k in ["edges0", "edges1", "edges2", "edges3", "other"])
            >= s["marked"]
        )
        marked[j] += s["marked"]
        if 20 * s["odd0"] > 11 * s["z0"] and 20 * s["odd1"] > 11 * s["z1"]:
            maj[j] += s["marked"]
    assert all(20 * o <= 11 * z for z, o in first.values())
    n = 2 * m
    heights = [0]
    for i in range(1, 2 * n + 1):
        heights.append(
            heights[-1] + (3 ** (50 * heights[-1]) * (1 << (37 * m)) < 1 << (50 * i))
        )
    checks = [n + (j * n) // NWIN for j in range(NWIN)]
    assert len(rows) == sum(p["rows"] for p in pop)
    assert len({r[1:3] for r in rows}) == len(rows)
    for p in pop:
        t = p["t"]
        assert t == 3 * m // 4 and p["r"] == t - 2 + (n - t) // 2
        assert (p["cut"] - 1) ** 1000 < 1 << (73 * m) <= p["cut"] ** 1000
        assert 3 ** (5 * p["k"] - 5 + 7 * m) < 2 ** (20 * m) < 3 ** (5 * p["k"] + 7 * m)
        assert (p["endmin"] - 1) * 1584963 < 3781051 * m <= p["endmin"] * 1584962
        num = high = sy = sz = 0
        for r in rows:
            mm, f, v, a, good, active, both, majority = r[:8]
            if f != p["prefix"]:
                continue
            assert mm == m and p["L"] <= v < 2 * p["L"]
            assert all(0 <= b <= FULL for b in r[5:])
            assert majority & ~both == 0
            assert all(b & ~both == 0 for b in r[8:])
            assert all(r[k + 4] & ~r[k] == 0 for k in range(8, 12))
            x = p["xw"] + (v << t)
            w = 0
            for i in range(n):
                if x & 1:
                    x = 3 * x + 1
                    w += 1
                x >>= 1
            assert w == p["r"] and 5 * w < 7 * m
            sy += x
            live = True
            j = mask = 0
            for i in range(n, 2 * n):
                b = x & 1
                if j < NWIN and i == checks[j]:
                    u = w - p["r"]
                    if 20 * u >= 11 * (i - n) and 20 * (u + b) >= 11 * (i - n + 1):
                        mask |= 1 << j
                    j += 1
                if b:
                    x = 3 * x + 1
                    w += 1
                x >>= 1
                live &= w >= heights[i + 1]
            assert (
                active == mask
                and w == p["r"] + a
                and good == int(live and w >= p["endmin"])
            )
            sz += x
            num += 1
            high += a >= p["k"]
        assert (num, high, sy, sz) == (p["rows"], p["high"], p["sumY"], p["sumZ"])
    for j in range(NWIN):
        assert sum((r[6] >> j) & 1 for r in rows) == marked[j]
        assert sum((r[7] >> j) & 1 for r in rows) == maj[j]
    print(
        m,
        len(rows),
        "paths;",
        len(first),
        "first states with a candidate second state. Largest first odd share",
        max(o / z for z, o in first.values()),
        flush=True,
    )


def main():
    root = Path("data/sixteen-windows")
    rates()
    for m in SHELLS:
        check(root, m)
    summary = [r for m in SHELLS for r in summarize(root, m)]
    for name, data in [("distribution", summary), ("forecasts", forecasts(summary))]:
        with (root / (name + ".csv")).open() as f:
            assert list(csv.DictReader(f)) == [
                {k: str(v) for k, v in r.items()} for r in data
            ]
    with (root / "control.csv").open() as f:
        rows = list(csv.DictReader(f))
        assert len(rows) == 24
        for x in rows:
            lo, hi, scale = map(int, (x["lo"], x["hi"], x["scale"]))
            assert 0 <= lo <= hi <= int(x["eligible"]) * scale and hi - lo <= int(
                x["eligible"]
            )
            assert x["expected"] == format(float(F(lo + hi, 2 * scale)), ".9g")
            assert int(x["actual"]) == next(
                r["tail"]
                for r in summary
                if (r["part"], r["m"], r["gate"], r["threshold"], r["type"])
                == (x["part"], 80, "active", 100000, int(x["type"]))
            )
    print("Distributions, forecasts and control table checked.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
