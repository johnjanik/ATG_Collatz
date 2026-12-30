"""Independently check whole-prefix arithmetic and rescore every table."""

import csv
import math
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import deficit_certificates as dc
import deficit_credits as cr
import deficit_explore as de
import deficit_returns as dr
import deficit_sample as ds
import deficit_tests as dt
import deficit_validate as dv
import deficit_windows as dw


def same(name, rows):
    with ds.path(name).open() as f:
        assert list(csv.DictReader(f)) == [
            {k: str(v) for k, v in r.items()} for r in rows
        ], name


def trace(x, n):
    w = 0
    for _ in range(n):
        bit = x % 2
        w += bit
        x = (3 * x + 1) // 2 if bit else x // 2
        yield bit, w, x


def direct(m, fold, select):
    t = 3 * m // 4
    L = 1 << (m - t)
    R = ds.population(m)
    valid = []
    for residue in range(1 << t) if m < 60 else [2**t - 1]:
        rows = list(trace(residue, t))
        if all(3**w >= 1 << i for i, (_, w, _) in enumerate(rows, 1)):
            valid.append((tuple(b for b, _, _ in rows), residue))
    valid.sort()
    if m == 60:
        assert valid[0][0] == (1,) * t
        valid = {R - 1: valid[0]}
    else:
        assert len(valid) == R
    r = next(w for w in range(2 * m) if 3**w >= 1 << (2 * m))
    k = de.goal(m)
    p = 3**r
    D = 1 << (2 * m + 1 - t)
    J = de.opportunities(m, r)
    bins = [(-p * v * 8 // D) % 4 for v in range(L, 2 * L)]
    if m < 60:
        assert J == [
            sum(bins[i] == bins[i + g] for i in range(L - g)) for g in range(L)
        ]
    powers = [3 ** (100 * j) for j in range(4 * m + 1)]
    summary = Counter()
    gap = defaultdict(Counter)
    flow = defaultdict(Counter)
    for rank in select:
        sw = []
        for v in range(L, 2 * L):
            start = valid[rank][1] + (1 << t) * v
            seq = list(trace(start, 4 * m))
            if not all(3**w >= 1 << i for i, (_, w, _) in enumerate(seq[: 2 * m], 1)):
                continue
            _, u, y = seq[2 * m - 1]
            if 5 * u >= 7 * m:
                continue
            _, end, z = seq[-1]
            good = powers[end] >= 1 << (351 * m) and all(
                powers[w] >= 1 << (100 * i - 74 * m)
                for i, (_, w, _) in enumerate(seq[2 * m :], 2 * m + 1)
            )
            summary.update(
                n=1, high=int(end - u >= k), sumY=y, sumZ=z, root=int(u == r)
            )
            sw.append((v, u, y, good, [b for b, _, _ in seq[2 * m :]]))
        cells = defaultdict(list)
        for v, u, y, good, bits in sw:
            good = good and len(sw) < L
            a = 0
            for i, b in enumerate(bits):
                d = flow[u, i, a]
                key = "odd" if b else "even"
                d[key] += 1
                d["good_" + key] += good
                a += b
            if good and u == r:
                cells[(4 * y - (8 * p * v + D - 1) // D) % 8].append((v, y % 2))
        weights = Counter()
        for cell in cells.values():
            z = len(cell)
            scale = L >> (z - 1).bit_length()
            summary.update(
                good=z, occupied=1, odd=sum(b for v, b in cell), diag=scale * z
            )
            for (v, a), (w, b) in combinations(cell, 2):
                gap[w - v].update(count=2, same=2 * int(a == b))
                weights[w - v] += 2 * scale
        for g, val in weights.items():
            gap[g].update(scaled=val, squared=val**2, support=1)
        off = sum(weights.values())
        summary.update(off=off, off2=off**2)
    for key in ["sumY", "sumZ"]:
        summary[key] %= 1 << 64
    summary.update(m=m, fold=fold, r=r, R=R, draws=len(select))
    return summary, gap, flow


def test_cpp():
    cases = [
        (16, 0, list(range(ds.population(16)))),
        (20, 1, list(range(ds.population(20)))),
        (24, 2, [0, 0, 1, 13, 207, 628, 7494] + ds.draw(24, 2)[:300]),
    ]
    cases.append((60, 3, [ds.population(60) - 1]))
    with TemporaryDirectory() as tmp:
        file = Path(tmp) / "check.csv"
        ds.run(cases, file)
        result = ds.read(file)
    for args, row in zip(cases, result["sample"], strict=True):
        m = args[0]
        s, gaps, flow = direct(*args)
        assert row == {k: s[k] for k in row}
        for name, d, cols in [("gap", gaps, ["g"]), ("flow", flow, ["u", "i", "a"])]:
            rows = [v for v in result[name] if v["m"] == m]
            assert len(rows) == len(d)
            for v in rows:
                key = tuple(v[k] for k in cols) if len(cols) > 1 else v[cols[0]]
                assert key in d and all(
                    d[key][k] == v[k] for k in ds.FIELDS[name][2 + len(cols) :]
                )


def check_scan(samples, gaps):
    bykey = {(s["m"], s["fold"]): s for s in samples}
    for s in samples:
        m = s["m"]
        L = 1 << (m // 4)
        assert s["draws"] == ds.N and s["R"] == ds.population(m)
        assert 3 ** (s["r"] - 1) < 1 << (2 * m) <= 3 ** s["r"]
        assert s["off"] ** 2 <= ds.N * s["off2"] <= ds.N * s["off"] * L**2
        assert s["diag"] + s["off"] <= L * s["good"]
    for x in gaps:
        s = bykey[x["m"], x["fold"]]
        L = 1 << (x["m"] // 4)
        assert 0 < x["support"] <= s["draws"]
        assert (
            x["scaled"] ** 2
            <= x["support"] * x["squared"]
            <= x["support"] * 16 * L * x["scaled"]
        )


def check_constants():
    H = 0.94995554
    nu = 0.79193428
    beta = nu - 0.75 * H
    assert beta - max(0.073, 0.071, 0.070, 0.005 + 0.01 * math.log2(6) + 0.04) > 0.0064
    assert nu - 0.25 - 0.534 > 0.0064
    assert beta - 0.0075 - (0.005 + 0.01 * math.log2(6) + 0.04) > 0.001
    entropy = -sum(x * math.log2(x) for x in (1 / 60, 59 / 60))
    assert beta - 0.014 - 0.24 * entropy - 0.004 * math.log2(183) > 0.006
    theta = 2 / math.log2(3) - 0.7
    assert (2 * (theta - 0.55) - 9 * 0.0015) ** 2 / (100 * math.log(2)) > 0.0000015
    assert 4 * (theta - 0.55) ** 2 / math.log(2) > 0.00081
    assert 327680 * math.exp(-2 * 65536 * 0.0115**2) < 0.01
    assert (19 * 32768 + 2) * math.exp(-21) + 32768 * math.exp(
        -2 * 262144 * 0.0085**2
    ) < 0.00048
    for m in ds.SHELLS:
        assert (1 - 2 ** (-1e-8 * m)) * (1 << (m // 4)) < 1


if __name__ == "__main__":
    check_constants()
    dr.exhaustive()
    ar, shifts = dr.experiment()
    same("returns", ar)
    same("shift_path", shifts)
    for m in (16, 20, 24):
        dw.examine(m, 8, True)
    same("windows", dw.examine(60, 12, False))
    test_cpp()
    s, g = ds.load("sample"), ds.load("gap")
    assert [(r["m"], r["fold"]) for r in s] == [
        (m, i) for m in ds.SHELLS for i in range(2)
    ]
    check_scan(s, g)
    out = dt.analysis(s, g)
    for name, rows in out.items():
        same(name, rows)
    same("credits", cr.credits(s, g))
    same("exposure", de.exposure(s, g))
    same("balance", de.flows(s, ds.load("flow")))
    pool, proof = dc.bounds(s, g)
    same("bounds", pool)
    same("certificates", proof)
    s, g = ds.load("validation_sample"), ds.load("validation_gap")
    assert [(r["m"], r["fold"]) for r in s] == [(60, i) for i in dv.FOLDS]
    check_scan(s, g)
    de.flows(s, ds.load("validation_flow"))
    pool, proof, res = dv.validation(s, g)
    same("validation_bounds", pool)
    same("validation_certificates", proof)
    print("Exact arithmetic, flow, gap, moment and table checks passed.")
    print("Preregistered outcomes", dt.score(out), "Independent validation", res)
