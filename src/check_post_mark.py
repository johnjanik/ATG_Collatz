"""Audit the registered outputs, with independent direct integer checks."""

import csv
import sys
from collections import Counter
from decimal import Decimal as D
from decimal import localcontext
from fractions import Fraction as F
from itertools import islice
from math import isqrt
from pathlib import Path

import post_mark as pm

ROOT = Path("data")


def read(suffix):
    with (ROOT / f"post_mark_{suffix}.csv").open() as f:
        return list(csv.DictReader(f))


def direct(n, m):
    x = n
    w = U = V = 0
    for i in range(4 * m):
        bit = x % 2
        x = (3 * x + 1) // 2 if bit else x // 2
        if i < m:
            w += bit
            if 3**w < 2 ** (i + 1):
                return None
            if i == m - 1:
                first = w
        elif i < 2 * m:
            w += bit
            if 3**w < 2 ** (i + 1):
                return None
            if i == 2 * m - 1:
                if 5 * w >= 7 * m:
                    return None
                Y = x
        elif i < 3 * m:
            U += bit * 2 ** (i - 2 * m)
        else:
            V += bit * 2 ** (i - 3 * m)
    return first, w, Y, U, V, x


def check_votes(row, m, U, V, small):
    """Compare the chunked vote routine with unskipped single-bit tests."""
    audit = pm.Audit(m, small)
    audit.vote(row)
    word = U + (V << m)
    first, votes = Counter(), Counter()
    a = 0
    for i in range(2 * m + 1):
        if not first and (i == 1 if small else 2000 * a >= 1100 * i + 27 * m):
            first[i, a] = 1
        if i == 2 * m:
            break
        bit = (word >> i) & 1
        if first and abs(100 * (audit.k - a - 1) - 55 * (2 * m - i - 1)) <= m:
            votes[i, a] += 20 * bit - 11
        a += bit
    assert first == audit.entries and votes == audit.band
    assert audit.B == int(a >= audit.k)


def check_direct():
    for m in (16, 18):
        found = {n: (y, u) for n, y, u in pm.complete(m)}
        real = {}
        for n in range(1 << m, 2 << m):
            value = direct(n, m)
            if value:
                _, u, y, x, v, z = value
                real[n] = y, u
                assert pm.continuation(y, m) == (x, v, z)
                check_votes((n, y, u), m, x, v, True)
        assert found == real
    for m in pm.LARGE:
        for batch in (0, 1):
            for n, y, u in islice(filter(None, pm.prescribed(m, batch)), 8):
                w, r, Y, x, v, z = direct(n, m)
                assert 3 ** (2 * w + m - 2) < 1 << (4 * m) <= 3 ** (2 * w + m)
                assert (Y, r) == (y, u) and pm.continuation(y, m) == (x, v, z)
                check_votes((n, y, u), m, x, v, False)
    for m in range(1, 9):
        hits = 0
        for x in range(1 << (2 * m)):
            if any(
                100 * (20 * (x & ((1 << i) - 1)).bit_count() - 11 * i) >= 27 * m
                for i in range(2 * m + 1)
            ):
                hits += 1
        assert hits == pm.fair_count(m)


def audit_events(data, kind):
    events = {}
    for r in read(kind + "_events"):
        m, b, i, a, c, v = (
            int(r[j]) for j in ("m", "batch", "i", "a", "entries", "band_signed_units")
        )
        key = (m, b)
        e = events.setdefault(key, pm.Audit(m, kind == "short"))
        assert 0 <= a <= i <= 2 * m
        if c:
            assert (
                i == 1
                if kind == "short"
                else 27 * m <= 100 * (20 * a - 11 * i) < 27 * m + 900
            )
            e.entries[i, a] = c
        if v:
            assert i < 2 * m and abs(100 * (e.k - a - 1) - 55 * (2 * m - i - 1)) <= m
            e.band[i, a] = v
    for (m, batch), r in data.items():
        k = int(r["k"])
        assert 3 ** (5 * (k - 1) + 7 * m) < 1 << (20 * m) <= 3 ** (5 * k + 7 * m)
        n = int(r["N"])
        e = events.get((m, batch), pm.Audit(m, kind == "short"))
        e.N = n
        e.B = e.high_at_entry = int(r["B"])
        e.states[0] = int(r["largest_initial_state"])
        result = e.summary(batch, None)
        assert int(r["crossings"]) == result["crossings"]
        for label in ("entry_credit", "full", "band"):
            assert result[label] == r[label]
        if kind == "long":
            assert n == (8192 if m <= 1024 else 4096)
            assert int(r["draws"]) >= n
        assert abs(D(r["full"]) + D(r["entry_credit"]) - D(r["B"]) / n) < D("1e-19")


def summarize():
    short = {(int(r["m"]), int(r["batch"])): r for r in read("short")}
    long = {(int(r["m"]), int(r["batch"])): r for r in read("long")}
    assert set(short) == {(m, -1) for m in pm.SMALL}
    assert set(long) == {(m, b) for m in pm.LARGE for b in (0, 1)}
    audit_events(short, "short")
    audit_events(long, "long")
    hist = read("distances")
    forecasts = [True] * 5
    rows = []
    for m in pm.SMALL:
        r = short[m, -1]
        N = int(r["N"])
        bulk = list(pm.complete(m)) if m <= 20 else None
        if m in (22, 24, 26):
            forecasts[2] &= D(r["full"]) < -abs(D(r["band"]))
        for side in "UV":
            p = [row for row in hist if row["side"] == side and int(row["m"]) == m]
            assert [int(row["distance"]) for row in p] == list(range(m + 1))
            counts = [int(row["ordered_pairs"]) for row in p]
            mass = isqrt(sum(counts))
            assert mass**2 == sum(counts) and (
                mass == N if side == "U" else 0 < mass <= N
            )
            assert counts[0] >= mass and (counts[0] - mass) % 2 == 0
            assert all(v >= 0 and v % 2 == 0 for v in counts[1:])
            if bulk is not None:
                seq = []
                for n, y, u in bulk:
                    _, _, _, x, v, _ = direct(n, m)
                    if side == "U":
                        seq.append(x)
                    elif 3 ** (10 * x.bit_count() + 7 * m) < 1 << (20 * m):
                        seq.append(v)
                ref = Counter((x ^ y).bit_count() for x in seq for y in seq)
                assert counts == [ref[j] for j in range(m + 1)]
            weights = [count * 28 ** (m - d) * 22**d for d, count in enumerate(counts)]
            den = N * N * 25**m
            M = F(sum(weights), den)
            if m in (22, 24, 26):
                # 2^(.0023667682*m) > (1+.693*.0023667682*m)
                # and R>.0023667682 (post_mark_bounds.py).
                forecasts[0] &= M < 1 + F("0.693") * F("0.0023667682") * m
                if side == "V":
                    forecasts[1] &= counts[0] > 2 * mass
            rows.append(
                {
                    "m": m,
                    "side": side,
                    "rows": mass,
                    "equal_pairs": counts[0],
                    "equal_weight": pm.ratio(weights[0], den),
                    "close_weight": pm.ratio(sum(weights[: m // 20 + 1]), den),
                    "full_moment": pm.ratio(sum(weights), den),
                }
            )
    pooled = []
    errors = []
    for m in pm.LARGE:
        pair = [long[m, b] for b in (0, 1)]
        assert pair[0]["fair_crossing"] == pair[1]["fair_crossing"]
        N = sum(int(t["N"]) for t in pair)
        C = sum(int(t["crossings"]) for t in pair)
        B = sum(int(t["B"]) for t in pair)
        f = D(pair[0]["fair_crossing"])
        full = sum(D(t["full"]) for t in pair) / 2
        if m <= 384:
            errors.extend(abs(D(t["crossings"]) / D(t["N"]) - f) for t in pair)
            forecasts[4] &= full < 0
        pooled.append(
            {
                "m": m,
                "N": N,
                "crossings": C,
                "high": B,
                "crossing_probability": pm.ratio(C, N),
                "fair": f,
                "entry_credit": sum(D(t["entry_credit"]) for t in pair) / 2,
                "full": full,
                "band": sum(D(t["band"]) for t in pair) / 2,
            }
        )
    forecasts[3] &= max(errors) < D(".03")
    for b in (0, 1):
        forecasts[3] &= int(long[768, b]["crossings"]) * 4 < int(
            long[128, b]["crossings"]
        )
    forecasts[4] &= sum(v["crossings"] for v in pooled if v["m"] in (768, 1024)) >= 10
    forecasts[4] &= sum(v["high"] for v in pooled if v["m"] in (768, 1024)) < 5
    print("Forecasts:", forecasts, "largest absolute difference", max(errors))
    assert forecasts == [True, False, True, True, True]
    for suffix, table in [("moments", rows), ("pooled", pooled)]:
        if "--write" in sys.argv:
            pm.write_csv(ROOT / f"post_mark_{suffix}.csv", table)
        assert read(suffix) == [
            {k: str(value) for k, value in r.items()} for r in table
        ]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_direct()
    with localcontext() as ctx:
        ctx.prec = 30
        summarize()
