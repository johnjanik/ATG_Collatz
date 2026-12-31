"""Verify arithmetic bounds and the released list-coverage counts."""

import csv
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

from check_ten_histories import path
from check_ten_histories import rates as previous_rates
from partner_summary import RUNS, forecasts, summarize
from ten_intersections import read


def log_bounds(x):
    # ln(x) = 2 atanh(z), with a geometric tail bound.
    z = (x - 1) / (x + 1)
    value = sum(2 * z ** (2 * j + 1) / (2 * j + 1) for j in range(50))
    err = 2 * abs(z) ** 101 / (101 * (1 - z * z))
    return value - err, value + err


def bounds():
    previous_rates()
    nu, h, gamma = map(F, (".79193428", ".94995554", ".933472"))
    ln2 = log_bounds(F(2))[0]
    p_lower = ln2 / log_bounds(F(3))[1]
    lam = F(".6309297")
    cost = -p_lower * log_bounds(lam)[0] - (1 - p_lower) * log_bounds(1 - lam)[0]
    assert cost < h * ln2
    assert (4 * h - 1 + (3 * F(".000788729") + F(".000005324")) / 4) / 3 < gamma
    assert F(1, 4) + F(".75") == 1
    assert F(".75") - F(".3039") + F(".08495") == F(".53105")
    assert nu - F(".75") * h - gamma * F(".08495") - F(4, 50000) > F(".000089")
    assert F(".75") + F(".08495") * F(4, 3) < 2
    assert F(".00008") - 178 * F("1e-11") > F(".000079")
    assert (10**5) ** (10 * 50) * 2**590 < 2 ** (178 * 50)
    assert 3**1000 > 2**1584
    assert 2 * (F("1.584") * F(".55") - 1) + F(".75") - F("1.585") / 50000 > F(".49")
    # Edge weights and the eight-corner drift bound.
    T, B, beta = map(F, (".188", ".00176", ".574"))
    C = (T * T + B) / 2
    assert F(2, 1001) < F(".003")
    assert (F(".003") / 2 + F(".001") / 4) / (1 - F(".003")) < B
    for u in [F(1, 2), F(1)]:
        assert B * u + T * T / (4 * u) <= C
        assert (
            u * (F(".25") + B) - C - beta / 2 + (T + abs(u - beta) / 2) ** 2 / (3 * u)
            < 0
        )
        assert u * (F(".5") + B) - C - beta + T * T / (2 * u) < 0
    assert T / 10 - C - F(".0002") == F(".000048")
    P = F("1.527")
    assert beta / (2 * T) < P
    w = F(".001")
    theta = 2 / F("1.584963") - F(".7")
    y = F(".55") * w
    z = P * w
    lower = (
        2 * theta * (w - w * w / 2)
        - 2 * (y - y * y / 2 + y**3 / 3)
        - F(".015") * (z + z * z / (2 * (1 - z)))
    )
    # ln 2 < .7 by the cubic truncation of exp(.7).
    assert 1 + F(".7") + F(".7") ** 2 / 2 + F(".7") ** 3 / 6 > 2
    assert lower > F(".7") * F("7e-7")
    assert F(".0064") - F(5, 50000) > F("7e-7")
    r = F("1.8e-11")
    assert nu - h * F(3, 4) - F(4, 50000) - r - F(".0793") > F(".00008")
    assert F(4, 50000) + r + (1 + 48 * F("2.585")) * F("1e-11") < F(".0001")
    # Common histories in up to 16 distinct windows.
    pmax = 16 * F("1e-11")
    assert F("1.18") * pmax < F("1e-8")
    assert F(4 * 16, 50000) + (F("2.8") + 48 * F("2.585")) * pmax < F(".0013")
    assert nu - h * F(3, 4) - F(".0013") - F(".078") > F(".00016")
    assert F("1.4") * F("1.584963") - 2 < F(".218949") < F(".75") - F(".53105")
    assert F(".078") - F(".0779") - 179 * pmax > F(".000079")
    assert 9 * F(".0779") == F(".7011")
    for q, k, b, e in [
        (2, 0, ".5417", "0"),
        (3, 0, ".3710", "0"),
        (4, 0, ".2003", "0"),
        (5, 0, ".0296", "0"),
        (2, 20, ".022", "0"),
        (4, 6, ".042", "0"),
        (2, 10, ".061", ".219"),
    ]:
        cost = F(".0013") + F(q - 1, 4) + F(b) - F(".006") - (q - 2) * F(".078")
        assert nu - cost - F(k, 100) * F("2.585") - F(e) > F(".001")
    depth = F("9.1e-8")
    assert depth - F("9e-8") == F("1e-9")
    assert F("9e-8") - F("1e-8") == F("8e-8")
    assert F(".015") - 100000 * depth - F(2, 601) > F(".002572")
    assert sum(1 - F(lag, 601) for lag in range(1, 601)) == 300
    assert 300 * 100000 * 3 * r + F(47, 50000) == F(".00256")
    assert 48 == 3 * 16
    print("All new rate inequalities verified with rational arithmetic.")


def check_run(root, run):
    data = root / run if run != "reference" else Path("data/ten96")
    pop = read(data / "ten_populations.csv")
    m = pop[0]["m"]
    assert [p["prefix"] for p in pop] == [0, 1]
    for p in pop:
        f = p["prefix"] + (2 if run == "96" else 0)
        x = p["xw"]
        t = p["t"]
        k = p["k"]
        assert 0 <= x < 2**t and p["L"] == 2 ** (m - t) and 4 * t == 3 * m
        assert p["r"] == t - 2 + (2 * m - t) // 2
        assert 3 ** (5 * (k - 1) + 7 * m) < 2 ** (20 * m) < 3 ** (5 * k + 7 * m)
        for i in range(t):
            assert (x & 1) == (i not in (t - 2 - 2 * f, t - 1 - 2 * f))
            x = (3 * x + 1) // 2 if x & 1 else x // 2
    paths = read(data / "ten_paths.csv")
    floors = [0]
    for j in range(1, 4 * m + 1):
        floors.append(
            floors[-1] + (3 ** (50 * floors[-1]) * 2 ** (37 * m) < 2 ** (50 * j))
        )
    anchors = {}
    hist = Counter()
    for r in paths:
        f = r["prefix"]
        path(pop[f], r)
        assert r["bits"] in (3, 7) and r["q0"] == r["q1"] == 3
        hist[f, r["q2"], r["bits"] // 4] += 1
        if r["q2"] == 3 and r["bits"] == 7:
            x = r["x"]
            ones = 0
            live = True
            for i in range(1, 4 * m + 1):
                if x & 1:
                    ones += 1
                x = (3 * x + 1) // 2 if x & 1 else x // 2
                if ones < floors[i]:
                    live = False
            assert (f, r["v"]) not in anchors
            anchors[f, r["v"]] = r["a"], int(live)
    for s in read(data / "ten_states.csv"):
        j = s["j"]
        cells = [c for c in read(data / "ten_cells.csv") if c["j"] == j]
        if not j:
            assert s["rows"] == sum(p["rows"] for p in pop)
        if j == 2:
            assert len(paths) == s["rows"]
            for c in cells:
                for b, z in enumerate([c["rows"] - c["odd"], c["odd"]]):
                    assert z == hist[c["prefix"], c["q"], b]
        assert sum(c["odd"] for c in cells) == s["odd"]
        assert sum(c["rows"] for c in cells) == s["rows"]
        assert sum(c["scale"] * c["pairs"] for c in cells) == s["offdiag"]
        gaps = [g for g in read(data / "ten_gap_weights.csv") if g["j"] == j]
        assert sum(g["gaps"] for g in gaps) == pop[0]["L"] - 1
        assert (
            sum(g["total_scaled_weight"] for g in gaps)
            == s["positive"] + s["negative"]
            == s["offdiag"]
        )
        assert (
            s["arcs_plus"] - s["unmatched_plus"]
            == s["arcs_minus"] - s["unmatched_minus"]
            == 16 * s["groups"]
        )
        assert (
            sum(s[k] for k in ["cut", "fail1", "fail2", "fail3", "pass"])
            == 16 * s["groups"]
        )
    rows = read(root / run / "coverage.csv")
    assert len(rows) == 7 * len(anchors)
    d = {(r["prefix"], r["v"], r["type"], r["matched"]): r for r in rows}
    assert len(d) == len(rows)
    for (p, v, c, b), r in d.items():
        assert r["m"] == m and anchors[p, v] == (r["a"], r["live"])
        assert 0 <= c <= 3 and b in (0, 1) and (c or b)
        assert r["high"] == int(r["a"] >= pop[p]["k"])
        assert r["lists"] == r["first"] * r["second"]
        assert 0 <= r["repeat"] <= min(r["first"], r["second"])
        assert not c or r["repeat"] == 0
        usable = (r["lists"] - r["repeat"]) * r["live"]
        assert 0 <= r["ten"] <= r["five"] <= r["two"] <= usable
        assert r["ten"] <= r["raw"] <= usable
        if not b:
            other = d[p, v, c, 1]
            assert other["first"] == r["first"]
            assert all(
                other[key] <= r[key] for key in ["second", "two", "five", "ten", "raw"]
            )
    if run == "reference":
        reference = read(data / "ten_coverage.csv")
        assert len(reference) == 3 * sum(
            a >= pop[p]["k"] for (p, _), (a, _) in anchors.items()
        )
        for r in reference:
            other = d[r["prefix"], r["v"], r["color"], 0]
            assert all(r[k] == other[k] for k in ("a", "first", "second", "lists"))
            assert r["extend"] == other["raw"] == other["ten"]
    print(
        run,
        len(paths),
        "paths,",
        len(anchors),
        "anchors,",
        len(rows),
        "coverage rows checked.",
    )


def check_peeling(root):
    def key(r):
        return r["prefix"], r["a"], r["v"]

    active = {
        key(r): (r["lists"], r["raw"])
        for r in read(root / "96" / "coverage.csv")
        if r["type"] == 0 and r["lists"] and 4 * r["ten"] >= 3 * r["lists"]
    }
    log = read(root / "peeling.csv")
    nsteps = max(r["iteration"] for r in log)
    assert all(2 <= r["iteration"] <= nsteps for r in log)
    sizes = [len(active)]
    for step in range(2, nsteps + 1):
        current = [r for r in log if r["iteration"] == step]
        assert len(current) == len(active) and {key(r) for r in current} == set(active)
        for r in current:
            lists, upper = active[key(r)]
            assert r["lists"] == lists and 0 <= r["covered_upper"] <= upper
            assert r["keep"] == int(4 * r["covered_upper"] >= 3 * lists)
        active = {
            key(r): (r["lists"], r["covered_upper"]) for r in current if r["keep"]
        }
        sizes.append(len(active))
    assert sizes == [1480, 403, 0]
    print("Checked exploratory deletion rounds:", sizes)


def main(root):
    bounds()
    for run in RUNS:
        check_run(root, run)
    check_peeling(root)
    table = [r for run in RUNS for r in summarize(run, root)]
    for name, expected in (("summary", table), ("forecasts", forecasts(table, root))):
        with (root / f"{name}.csv").open() as f:
            assert list(csv.DictReader(f)) == [
                {k: str(v) for k, v in r.items()} for r in expected
            ]
    print("Summary and all preregistered outcomes match.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path("data/partner-coverage"))
