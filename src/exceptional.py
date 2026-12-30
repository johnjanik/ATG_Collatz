"""Preregistered word counts and deterministic selection tests at ae07015."""

import argparse
import csv
import subprocess
from fractions import Fraction as Q
from functools import cache
from itertools import groupby
from math import comb, isqrt

import numpy as np

import intermediate as study
import intermediate_local as loc
import intermediate_spectrum as spec

DATA = study.DATA
BUILD = study.ROOT / "build"
PAIRS = (25, 27, 31)
PROJECTIONS = (33, 35, 37, 39, 41)
DESIGNS = ("consecutive", "interlaced")
CUTS = ("50", "60", "70", "80", "90", "100", "t")
BIN = BUILD / "exceptional-list.bin"
HIST = BUILD / "exceptional-pair.raw"
SIGN = BUILD / "exceptional-local.csv"


def save(name, rows):
    with (DATA / f"exceptional_{name}.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load(name):
    with (DATA / f"exceptional_{name}.csv").open() as f:
        return [
            {k: (v if k == "design" else int(v)) for k, v in row.items()}
            for row in csv.DictReader(f)
        ]


def parameter_string(ms):
    lines = []
    for m in ms:
        a = study.parameters(m).split()
        lines.append(" ".join(a[:2] + a[4:]) + "\n")
    return "".join(lines)


def projection_census(ms=PROJECTIONS, file=BIN, exe="exceptional_lists"):
    with file.open("wb") as f:
        subprocess.run(
            [BUILD / exe], input=parameter_string(ms), text=True, stdout=f, check=True
        )


def pair_census(ms=PAIRS, file=HIST, sign=SIGN):
    raw = sign.with_suffix(".raw")
    pooled = sign.with_suffix(".totals")
    pooled.write_text(spec.census(ms, raw))
    loc.compress(raw, sign, pooled)
    with file.open("w") as f:
        subprocess.run(
            [BUILD / "intermediate_pairs", "--words"],
            input="".join(map(study.parameters, ms)),
            text=True,
            stdout=f,
            check=True,
        )


def scan_peaks():
    with (DATA / "exceptional_peaks.csv").open("w") as f:
        subprocess.run(
            [BUILD / "exceptional_peaks"],
            input=study.parameters(25),
            text=True,
            stdout=f,
            check=True,
        )


def scan_intervals(ms=PAIRS, file=DATA / "exceptional_intervals.csv", end=0):
    with file.open("w") as f:
        data = "".join(
            f"{int(threshold(m)[end] * 10**16)} {study.parameters(m)}" for m in ms
        )
        subprocess.run(
            [BUILD / "exceptional_intervals"],
            input=data,
            text=True,
            stdout=f,
            check=True,
        )


@cache
def threshold(m, rate=159):
    """Enclose 2^(rate m/100000) using directed rational series."""
    # log 2 is twice the series for atanh(1/3).
    lo = 2 * sum(Q(1, 3) ** (2 * i + 1) / (2 * i + 1) for i in range(21))
    hi = lo + Q(1, 3) ** 42

    def exp_bounds(x):
        acc = p = Q(1)
        assert 0 < x < 1
        for j in range(1, 15):
            p = p * x / j
            acc += p
        return acc, acc + p * x / 14

    scale = 10**16
    l = int(exp_bounds(lo * Q(rate * m, 100000))[0] * scale)
    u = int(exp_bounds(hi * Q(rate * m, 100000))[1] * scale) + 1
    assert u - l <= 2
    return Q(l, scale), Q(u, scale)


def reaches(x, m, rate=159):
    l, u = threshold(m, rate)
    assert x <= l or x >= u, (x, l, u)
    return x >= u


def cells_from_hist(file=HIST, sign=SIGN):
    rows = []
    with sign.open() as f:
        walsh = [tuple(map(int, row.values())) for row in csv.DictReader(f)]
    with file.open() as f:
        for i, (key, group) in enumerate(
            groupby(
                csv.DictReader(f),
                key=lambda z: tuple(int(z[k]) for k in ("m", "block", "word")),
            )
        ):
            m, j, x = key
            seq = [{k: int(v) for k, v in row.items()} for row in group]
            p = seq[0]
            N, n = p["N"], p["viable"]
            a, q, L, b, _ = loc.constants(m, j)
            assert (
                b == 2
                and p["outside"] == L
                and p["left"] == a
                and 2 ** p["length"] == q
            )
            assert walsh[i][:-1] == (m, j, x, n)
            assert [z["A"] for z in seq] == list(range(L + 1))
            assert sum(z["pairs"] for z in seq) == n * (n - 1)
            assert all(
                z["far"] == z["pairs"] - z["near_start"] - z["near_end"] + z["both"]
                and 0 <= z["far"] <= z["pairs"]
                and z["far"] % 2 == 0
                for z in seq
            )
            row = {
                "m": m,
                "block": j,
                "word": x,
                "N": N,
                "B": p["B"],
                "n": n,
                "scaled": walsh[i][-1],
            }
            row.update(
                {
                    k: sum(z[k] for z in seq)
                    for k in ("pairs", "near_start", "near_end", "both", "far")
                }
            )
            row["full_sum"] = sum(z["pairs"] * comb(z["A"], b) for z in seq) + n * comb(
                L, b
            )
            row["full_sq"] = (
                sum(z["pairs"] * comb(z["A"], b) ** 2 for z in seq)
                + n * comb(L, b) ** 2
            )
            row.update({f"far_{h}": seq[h]["far"] if h <= L else 0 for h in range(29)})
            rows.append(row)
    assert len(rows) == len(walsh)
    return rows


def projected_data(f, m, test_b=None):
    def read(n):
        a = np.fromfile(f, dtype="<u8", count=n)
        assert len(a) == n
        return a

    N, B = map(int, read(2))
    b = test_b or (m + 19) // 20
    for j in range(8):
        ell = m * (j + 1) // 4 - m * j // 4
        q = 2**ell
        ary = read(q * 10 * 4**b).reshape(q, 2, 5, 4**b)
        eligible = (ary & 0xFFFFFFFF).astype("int64")
        high = (ary >> 32).astype("int64")
        assert np.all(eligible >= high)
        for w, total in [(eligible, None), (high, B)]:
            s = w.sum(axis=-1)
            assert np.all(s == s[:, 0, 0, None, None])
            if total is not None:
                assert int(s[:, 0, 0].sum()) == total
            # Two different partitions of the same 5b positions. Their
            # four marginal counts must agree for every position and word.
            for pos in range(5 * b):

                def margin(d, i, slot, w=w, q=q):
                    return (
                        w[:, d, i]
                        .reshape(q, 4 ** (b - slot - 1), 4, 4**slot)
                        .sum(axis=(1, 3))
                    )

                assert np.array_equal(
                    margin(0, pos // b, pos % b), margin(1, pos % 5, pos // 5)
                )
        yield j, N, B, eligible, high


def summarize_projections(file=BIN, ms=PROJECTIONS):
    rows = []
    with file.open("rb") as f:
        for m in ms:
            for j, N, B, tables, high in projected_data(f, m):
                q, _, _, Z = tables.shape
                unit = q * Z
                # Comparing an integer occupancy with t*N/unit.
                lo, hi = threshold(m)
                cut = int(lo * N / unit) + 1
                assert cut > hi * N / unit
                assert 5 * int(tables.max()) * N < 2**63
                for h, design in enumerate(DESIGNS):
                    g = tables[:, h]
                    n = g[:, 0].sum(axis=-1)
                    bh = high[:, h, 0].sum(axis=-1)
                    peaks = g.max(axis=2)
                    enough = g >= cut
                    near = 50 * g * unit >= 51 * N
                    stats = {
                        "n": n,
                        "high": bh,
                        "peak_sum": peaks.sum(axis=1),
                        "square_sum": (g * g).sum(axis=(1, 2)),
                        "peak_min": peaks.min(axis=1),
                        "pass_min": (g * enough).sum(axis=-1).min(axis=1),
                        "high_min": (high[:, h] * enough).sum(axis=-1).min(axis=1),
                        "events": (g * near).sum(axis=(1, 2)),
                        "high_events": (high[:, h] * near).sum(axis=(1, 2)),
                    }
                    for x in range(q):
                        row = {
                            "m": m,
                            "block": j,
                            "word": x,
                            "design": design,
                            "N": N,
                            "B": B,
                        }
                        row.update({key: int(v[x]) for key, v in stats.items()})
                        rows.append(row)
        assert not f.read(1)
    return rows


def masses(base, rows, values, m):
    l, u = threshold(m)
    for c in CUTS:
        t = u if c == "t" else Q(int(c), 100)
        base[f"at_{c}"] = sum(z["n"] for z, v in zip(rows, values) if v >= t)
    assert not any(l < v < u for v in values)


def one_pair(z):
    m, j, n, N = z["m"], z["block"], z["n"], z["N"]
    a, q, L, b, offset = loc.constants(m, j)
    common = Q(q * 4**b, N * N * comb(L, b))
    K = common * sum(
        z[f"far_{i}"] * comb(i, b) for i in range(L + 1) if study.central(m, i)
    )
    c = Q(q * n, N)
    D = Q(z["scaled"], comb(L, b) * (N << a) ** 2)
    h = c + offset
    low, high = threshold(m)

    def capped(t):
        if t > h and (t - h) ** 2 > (4**b - 1) * D:
            return Q(0), False
        F = c if t <= h else min(c, t * D / (t - h) ** 2)
        return min(F / q, K / t), True

    lo, p = capped(high)
    hi, r = capped(low)
    assert p == r and lo <= hi
    assert K <= common * z["full_sum"]
    return K, K * N / n if n else Q(0), lo, hi, p


def pair_blocks(words):
    out = []
    for (m, j), g in groupby(words, lambda z: (z["m"], z["block"])):
        rows = list(g)
        N = rows[0]["N"]
        assert [z["word"] for z in rows] == list(range(loc.constants(m, j)[1]))
        vals = [one_pair(z) for z in rows]
        K, R, lo, hi, passing = zip(*vals)
        lower = sum(lo)
        upper = sum(hi)
        assert upper - lower < Q(1, 10**12)
        item = {
            "m": m,
            "block": j,
            "N": N,
            "B": rows[0]["B"],
            "n": sum(z["n"] for z in rows),
            "R_max": float(max(R)),
            "K": float(sum(K)),
            "sum_lower": int(lower * 10**12),
            "sum_upper": int(upper * 10**12) + 1,
            "U_words": sum(passing),
        }
        masses(item, rows, R, m)
        out.append(item)
    return out


def sqrt_up(v, scale=10**12):
    assert v >= 0
    root = isqrt(v.numerator * scale**2 // v.denominator)
    return Q(root + (root**2 * v.denominator < v.numerator * scale**2), scale)


def spectral(z):
    """An outward bound for a subset satisfying the restricted degree test."""
    m, j, N, n = z["m"], z["block"], z["N"], z["n"]
    _, q, L, b, _ = loc.constants(m, j)
    a = Q(q, N)
    c = n * a
    factor = Q(4**b, comb(L, b))
    g = a * factor * z["full_sum"] / n - c
    frob = a * a * (z["full_sq"] * factor * factor - 2 * z["full_sum"] * factor + n * n)
    diag = (
        c
        * c
        * sum(
            comb(L, s) * 3**s * Q(comb(L - s, b - s), comb(L, b)) ** 2
            for s in range(1, b + 1)
        )
    )
    rho = min(sqrt_up(frob), c * b / L + sqrt_up(frob - diag))
    R = one_pair(z)[1]
    low = threshold(m)[0]
    p = min(Q(1), R / low)
    cap = rho + p * max(Q(0), c + g - rho) + sqrt_up(g * rho)
    return c, g, rho, p, cap


def core_blocks(words):
    peaks = {(z["block"], z["word"]): z for z in load("peaks")}
    out = []
    for (m, j), group in groupby(words, lambda z: (z["m"], z["block"])):
        rows = list(group)
        _, q, L, b, _ = loc.constants(m, j)
        N = rows[0]["N"]
        top = Q(0)
        bounds = []
        remaining = 0
        for z in rows:
            cap = spectral(z)[-1]
            bounds.append(cap)
            possible = cap >= threshold(m)[0]
            if possible:
                remaining += z["n"]
            if m == 25:
                x = peaks[j, z["word"]]
                assert x["n"] == z["n"]
                assert x["sum"] == sum(
                    z[f"far_{a}"] * comb(a, b)
                    for a in range(L + 1)
                    if study.central(m, a)
                )
                top = max(top, Q(q * 4**b * x["peak"], N * comb(L, b)))
        out.append(
            {
                "m": m,
                "block": j,
                "words": q,
                "threshold_down": int(threshold(m)[0] * 10**9),
                "cap_up": int(max(bounds) * 10**9) + 1,
                "possible_words": sum(v >= threshold(m)[0] for v in bounds),
                "possible_mass": remaining,
                "direct_up": int(top * 10**9) + 1 if m == 25 else "",
            }
        )
    return out


def design_blocks(words):
    out = []
    for (m, j, h), g in groupby(words, lambda z: (z["m"], z["block"], z["design"])):
        rows = list(g)
        N = rows[0]["N"]
        _a, q, _L, b, _ = loc.constants(m, j)
        assert [z["word"] for z in rows] == list(range(q))
        unit = Q(q * 4**b, 5 * N)
        peaks = [z["peak_sum"] * unit for z in rows]
        avg = [z["square_sum"] * unit / z["n"] if z["n"] else Q(0) for z in rows]
        assert all(0 <= v <= p for v, p in zip(avg, peaks))
        item = {
            "m": m,
            "block": j,
            "design": h,
            "N": N,
            "B": rows[0]["B"],
            "P_max": float(max(peaks)),
            "A_max": float(max(avg)),
        }
        for col in ("n", "high", "events", "high_events", "pass_min", "high_min"):
            item[col] = sum(z[col] for z in rows)
        for tag, vs in (("P", peaks), ("A", avg)):
            d = {}
            masses(d, rows, vs, m)
            item.update({tag + "_" + k: v for k, v in d.items()})
        out.append(item)
    return out


def joint_blocks(words):
    first = {
        (z["m"], z["block"], z["word"]): z for z in words if z["design"] == DESIGNS[0]
    }
    out = []
    for (m, j), g in groupby(words, lambda z: (z["m"], z["block"])):
        nwords = mass = high = face = 0
        for z in g:
            if z["design"] == DESIGNS[0]:
                continue
            a = first[m, j, z["word"]]
            assert (a["n"], a["high"]) == (z["n"], z["high"])
            u = min(a["pass_min"], z["pass_min"])
            nwords += int(u > 0)
            mass += u
            high += min(a["high_min"], z["high_min"])
            q = loc.constants(m, j)[1]
            if reaches(Q(q * z["n"], z["N"]), m):
                face += z["n"]
        out.append(
            {
                "m": m,
                "block": j,
                "N": z["N"],
                "B": z["B"],
                "possible_words": nwords,
                "upper_starts": mass,
                "upper_high": high,
                "block_only": face,
            }
        )
    return out


def results(ps, ds):
    print("A   m max_R original_interval x1e-12    K_total   upper_words")
    flags = [True] * 5
    for m in PAIRS:
        s = [z for z in ps if z["m"] == m]
        assert len(s) == 8
        mx = max(z["R_max"] for z in s)
        low = sum(z["sum_lower"] for z in s)
        high = sum(z["sum_upper"] for z in s)
        print(m, mx, low, high, sum(z["K"] for z in s), sum(z["U_words"] for z in s))
        assert low > 10**12 or high < 10**12
        flags[0] &= sum(z["at_90"] for z in s) == 0
        flags[1] &= low > 10**12
    for design in DESIGNS:
        print(design, "m, N, B, max_A, max_P, mean mass A, P, hits, rate, cap mass")
        peaks = {}
        rates = {}
        for m in PROJECTIONS:
            s = [z for z in ds if z["m"] == m and z["design"] == design]
            assert len(s) == 8
            N = s[0]["N"]
            a = max(z["A_max"] for z in s)
            peaks[m] = max(z["P_max"] for z in s)
            e = sum(z["events"] for z in s[:4])
            assert all(z["n"] == N for z in s[:4])
            rates[m] = Q(e, 20 * N)
            at = sum(z["A_at_t"] for z in s)
            pt = sum(z["P_at_t"] for z in s)
            print(
                m,
                N,
                s[0]["B"],
                a,
                peaks[m],
                at,
                pt,
                e,
                float(rates[m]),
                sum(z["pass_min"] for z in s) / N,
            )
            if m >= 37:
                flags[2] &= at == 0
            if m >= 39:
                flags[3] &= pt == 0
        flags[3] &= peaks[41] > peaks[39]
        flags[4] &= rates[41] >= 2 * rates[39] and rates[41] < Q(1, 10)
        print("rate ratio", float(rates[41] / rates[39]) if rates[39] else None)
        if not rates[39]:
            flags[4] = None
    flags[2] &= any(z["A_at_t"] for z in ds if z["m"] == 33)
    print("Forecasts", flags)
    return flags


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument(
        "--reuse",
        action="store_true",
        help="Rebuild the summaries from the integer tables",
    )
    p.add_argument(
        "--raw", action="store_true", help="Compress existing scanner output"
    )
    args = p.parse_args()
    if not args.reuse:
        scan_peaks()
        scan_intervals()
        if not args.raw:
            pair_census()
            projection_census()
        save("pairs", cells_from_hist())
        save("lists", summarize_projections())
    ps = pair_blocks(load("pairs"))
    ds = design_blocks(load("lists"))
    results(ps, ds)
    save("pair_blocks", ps)
    save("list_blocks", ds)
    save("cores", core_blocks(load("pairs")))
    save("joint", joint_blocks(load("lists")))
