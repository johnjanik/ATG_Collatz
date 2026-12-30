"""Independent small-orbit, projection, interval and population certificates."""

import csv
import subprocess
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import exceptional as ex
import exceptional_drift as drift
import exceptional_masks as masks
import exceptional_splits as splits
from check_shared import PL, PU, entropy, logs


def brute(m):
    """Test every input, stopping only if its membership in S fails."""
    k = next(w for w in range(2 * m + 1) if 3 ** (5 * w + 7 * m) >= 2 ** (20 * m))
    ok = [next(w for w in range(i + 1) if 3**w >= 2**i) for i in range(2 * m + 1)]
    for n in range(1 << m, 2 << m):
        x = n
        c = 0
        for i in range(1, 2 * m + 1):
            c += x % 2
            if c < ok[i]:
                break
            x = (3 * x + 1) // 2 if x % 2 else x // 2
        else:
            if 5 * c >= 7 * m:
                continue
            y = x
            bits = []
            for _ in range(2 * m):
                bits.append(x % 2)
                x = (3 * x + 1) // 2 if x % 2 else x // 2
            yield (n, y, x), bits, sum(bits) >= k


def eligible(rows, m, j):
    start = m * j // 4
    end = m * (j + 1) // 4
    k = ex.study.threshold(m)
    for values, bits, high in rows:
        if sum(bits[:start]) + 2 * m - start < k:
            continue
        word = sum(d << i for i, d in enumerate(bits[start:end]))
        yield word, values, bits, high


def literal_intervals(tmp):
    file = tmp / "intervals.csv"
    ex.scan_intervals((10, 11, 13), file)
    expected = []
    ties = False
    for m in (10, 11, 13):
        rows = list(brute(m))
        for j in range(8):
            v = list(eligible(rows, m, j))
            q = 2 ** (m * (j + 1) // 4 - m * j // 4)
            # Delete an incidence if any value interval containing it
            # fails. Include all tied values or none.
            bad = [set() for _ in range(3)]
            l, h = ex.threshold(m)
            for k in range(3):
                distinct = sorted({e[1][k] for e in v})
                ties |= len(distinct) < len(v)
                for i, left in enumerate(distinct):
                    for right in distinct[i:]:
                        ids = [p for p, e in enumerate(v) if left <= e[1][k] <= right]
                        count = Counter(v[p][0] for p in ids)
                        for x, n in count.items():
                            ratio = Q(q * n, len(ids))
                            assert ratio <= l or ratio >= h
                            if ratio <= l:
                                bad[k].update(p for p in ids if v[p][0] == x)
            for x in range(q):
                ids = {p for p, e in enumerate(v) if e[0] == x}
                high = {p for p in ids if v[p][3]}
                common = ids.difference(*bad)
                expected.append(
                    [
                        m,
                        j,
                        x,
                        len(ids),
                        len(high),
                        *[len(ids - s) for s in bad],
                        len(common),
                        len(common & high),
                    ]
                )
    with file.open() as f:
        actual = [list(map(int, r.values())) for r in csv.DictReader(f)]
    assert expected == actual and ties
    print(
        "All literal value intervals in three orders including tied labels agree on m=10,11,13."
    )


def literal_designs(tmp):
    m = 21
    rows = list(brute(m))
    for b in (2, 3):
        out = tmp / "lists.bin"
        with out.open("wb") as f:
            subprocess.run(
                [ex.BUILD / "exceptional_lists"] + (["--test-three"] if b == 3 else []),
                input=ex.parameter_string([m]),
                text=True,
                stdout=f,
                check=True,
            )
        with out.open("rb") as f:
            for j, N, B, g, h in ex.projected_data(f, m, b):
                assert (N, B) == (len(rows), sum(row[2] for row in rows))
                expected = np.zeros_like(g)
                top = np.zeros_like(h)
                a, e = m * j // 4, m * (j + 1) // 4
                outside = [v for v in range(m) if 2 * v >= e] + [
                    v for v in range(m) if 2 * v + 1 < a
                ]
                assert len(outside) >= 5 * b
                for x, _, bits, high in eligible(rows, m, j):
                    w = [bits[2 * v] + 2 * bits[2 * v + 1] for v in outside[: 5 * b]]
                    for i in range(5):
                        for d, sel in enumerate((w[b * i : b * (i + 1)], w[i::5])):
                            z = sum(4**t * y for t, y in enumerate(sel))
                            expected[x, d, i, z] += 1
                            top[x, d, i, z] += int(high)
                assert np.array_equal(expected, g) and np.array_equal(top, h)
    print("Every projected list cell agrees on m=21 for both 2 and 3 letters.")


def compare(name, rows):
    with (ex.DATA / f"exceptional_{name}.csv").open() as f:
        assert list(csv.DictReader(f)) == [
            {k: str(v) for k, v in r.items()} for r in rows
        ], name


def verify_pair():
    words = ex.load("pairs")
    marks = ex.load("intervals")
    assert len(words) == len(marks)
    for z, a in zip(words, marks):
        assert all(z[k] == a[k] for k in ("m", "block", "word", "n"))
        assert (
            0
            <= a["high_three"]
            <= a["all_three"]
            <= min(a[k] for k in ("initial", "middle", "terminal"))
        )
        m, j, n = z["m"], z["block"], z["n"]
        assert z["pairs"] == n * (n - 1)
        assert z["far"] == z["pairs"] - z["near_start"] - z["near_end"] + z["both"]
        assert sum(z[k] for k in z if k.startswith("far_")) == z["far"]
        _, q, L, b, _ = ex.loc.constants(m, j)
        K, R, lo, hi, _ = ex.one_pair(z)
        assert 0 <= lo <= hi <= Q(n, z["N"])
        assert K == R * n / z["N"]
        # Independent bound on possible internal score, in decimal
        # arithmetic using the first two uncentered moments.
        with localcontext() as ctx:
            ctx.prec = 45
            D = Decimal
            c = D(n) * q / z["N"]
            u = D(4**b) / comb(L, b)
            g = c * (u * z["full_sum"] / (n * n) - 1)
            tr = c * c * (1 + (u * u * z["full_sq"] - 2 * u * z["full_sum"]) / (n * n))
            diagonal = c * c * (D(12) / L + D(9) / comb(L, 2))
            rho = min(tr.sqrt(), c * 2 / L + (tr - diagonal).sqrt())
            frac = min(
                D(1), (D(R.numerator) / R.denominator) / D(2) ** (D(159 * m) / 100000)
            )
            val = rho + frac * max(0, c + g - rho) + (g * rho).sqrt()
            cap = ex.spectral(z)[-1]
            rounded = D(cap.numerator) / cap.denominator
            assert val <= rounded <= val + D("1e-10")
    for m in ex.PAIRS:
        subset = [r for r in words if r["m"] == m]
        prior = [z for z in marks if z["m"] == m]
        for j in range(8):
            assert sum(x["high"] for x in prior if x["block"] == j) == subset[0]["B"]
        print(
            "Intervals",
            m,
            [
                sum(x[k] for x in prior)
                for k in (
                    "n",
                    "initial",
                    "middle",
                    "terminal",
                    "all_three",
                    "high_three",
                )
            ],
        )
    # Recover every individual anchor by ordinary forward iterations.
    for a in ex.load("peaks"):
        n = a["anchor"]
        m = 25
        j = a["block"]
        start, end = 2 * m + m * j // 4, 2 * m + m * (j + 1) // 4
        x = n
        word = 0
        odd = 0
        for i in range(4 * m):
            if i == start:
                assert x % 2 ** (end - start) == a[
                    "residue"
                ] and odd + 4 * m - i >= ex.study.threshold(m)
            if i == 2 * m:
                assert 5 * odd < 7 * m
                odd = 0
            if start <= i < end:
                word |= (x % 2) << (i - start)
            odd += x % 2
            if i < 2 * m:
                assert 3**odd >= 2 ** (i + 1)
            x = (3 * x + 1) // 2 if x % 2 else x // 2
        assert (x, word) == (a["terminal"], a["word"])
    ps = ex.pair_blocks(words)
    compare("pair_blocks", ps)
    cores = ex.core_blocks(words)
    compare("cores", cores)
    assert all(
        int(z["direct_up"] if z["m"] == 25 else z["cap_up"]) < z["threshold_down"]
        for z in cores
    )
    print(
        "Original cap, spectral estimates and independent m=25 row certificates verified."
    )
    return ps


def verify_designs():
    ds = ex.load("lists")
    for z in ds:
        m, _j, n = z["m"], z["block"], z["n"]
        dim = 4 ** ((m + 19) // 20)
        assert z["peak_min"] * 5 <= z["peak_sum"] <= n * 5
        assert z["peak_sum"] * n >= z["square_sum"] >= 5 * n**2 / dim
        assert 0 <= z["high_min"] <= z["pass_min"] <= n
        assert 0 <= z["high_events"] <= z["events"] <= 5 * n
    ss = ex.design_blocks(ds)
    compare("list_blocks", ss)
    joint = ex.joint_blocks(ds)
    compare("joint", joint)
    assert all(x["high"] == x["B"] for x in ss)
    print("Both designs, all thresholds and joint bounds verified.")
    return ss


def margins():
    b = Q(".002767")
    eta = Q(".00117")
    delta = Q(".00313428")
    tau = Q(".00159")
    assert 2 * Q(".041") ** 2 / 4 > eta * Q(".694")
    assert 2 * PL - Q(".7") - Q(".041") > Q(".5208")
    assert (1 - 4 * Q(".078")) * PU + Q(".041") < Q(".476")
    assert 2 * PL - Q(".7") - (Q(".52") + Q(".08") * Q(".48")) > Q(".0034")
    assert 2 * Q(".0034") ** 2 / 4 > Q(".00000833") * Q(".6932")
    assert b - tau > eta and delta - Q(".0019") > eta and Q(".004729") - tau > eta
    assert b / 2 - Q(".0002") > eta
    assert Q(".79193428") - eta - Q(".6888") == Q(".10196428")
    assert (1 - entropy(2 * PL - Q(".7"), 0)) / 4 > b
    assert (1 - entropy((1 - 4 * Q(".078")) * PU, 0)) / 4 > b
    assert logs(3)[0] > 1 / PU
    for m in (*ex.PAIRS, *ex.PROJECTIONS):
        for rate in (159, 20):
            l, h = ex.threshold(m, rate)
            with localcontext() as ctx:
                ctx.prec = 50
                v = Decimal(2) ** (Decimal(rate * m) / 100000)
                assert (
                    Decimal(l.numerator) / l.denominator
                    < v
                    < Decimal(h.numerator) / h.denominator
                )
    print("Rate inequalities and threshold enclosures passed.")


if __name__ == "__main__":
    margins()
    with TemporaryDirectory() as d:
        literal_intervals(Path(d))
        literal_designs(Path(d))
    p = verify_pair()
    s = verify_designs()
    compare("masks", masks.summarize(ex.load("pairs"), ex.load("lists")))
    split_rows = splits.summarize(
        ex.load("pairs"), ex.load("intervals"), ex.load("lists")
    )
    compare("splits", split_rows)
    for row in split_rows:
        assert row["both_high"] <= row["both"] <= min(row["forward"], row["reverse"])
        if row["m"] >= 31:
            assert row["forward_peak"] == row["reverse_peak"] == 0
    # On a longer synthetic word check the omitted end and the tie at 13/25.
    for bits in (list(range(25)), list(reversed(range(25)))):
        hist = [12, 13, 24, 27, 4, 3, 5, 10]
        order = [1 << i for i in bits[:24]]
        ans = splits.crossings(hist, order)
        for x in range(8):
            peers = list(range(8))
            score = 0
            for bit in order:
                prob = Q(
                    sum(hist[r] for r in peers if r & bit), sum(hist[r] for r in peers)
                )
                score += prob > Q(".52")
                peers = [r for r in peers if ((x ^ r) & bit) == 0]
            assert ans[x] == score
    assert splits.crossings([12, 13], [1]) == [0, 0]
    bias = drift.summarize(ex.load("pairs"), ex.load("lists"))
    compare("drift", bias)
    for r in ex.load("masks"):
        t = [z for z in bias if (z["m"], z["block"]) == (r["m"], r["block"])]
        assert sum(z["eligible"] for z in t) == r["marked"]
        assert all(z["forward"] == z["reverse"] == z["both"] == 0 for z in t)
    with TemporaryDirectory() as d:
        path = Path(d) / "intervals.csv"
        ex.scan_intervals(file=path, end=1)
        assert path.read_bytes() == (ex.DATA / "exceptional_intervals.csv").read_bytes()
    print("Conditional counts, two readings and upper interval thresholds agree.")
    assert ex.results(p, s) == [True, True, False, True, True]
