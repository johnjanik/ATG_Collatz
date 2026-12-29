"""Rational margins and independent checks of paired Collatz residues."""

import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from math import comb, log2
from pathlib import Path

from check_increments import DATA
from check_shared import PL, PU, entropy, logs
from four_block import future_threshold
from run_agreements import FILES


def certificate():
    # logs brackets log base 2. entropy(p,0) is an upper bound.
    a, A = logs(3)
    assert PL < 1 / A < 1 / a < PU
    theta = 2 * PL - F(".7")
    sigma = entropy(2 * PU - F(".5"), 1)
    assert sigma > F(".79193428")
    t, z = F(1, 40), F(3, 1000)
    g = 2 * (
        2 * (theta * logs(1 + z)[0] + (1 - theta) * logs(1 - z)[0])
        - logs(1 + z * z / t)[1]
    )
    assert g > F(".00107734")
    rate = F(1, 20)
    assert F(1, 2) * 4 * t / (1 + 3 * t) < rate
    for x in [F(1, 2), F(".87")]:
        d = 2 * rate + x * entropy(rate / x, 1) - entropy(rate, 0)
        f = x * logs(1 + 3 * t)[1] + (1 - x) * logs(1 - t)[1]
        assert d - f > F(".0036")
        if x == F(".87"):
            assert 2 * rate + x * entropy(rate / x, 0) - entropy(rate, 1) < F(".08968")
    k = (F("1.4") * A - 1) / 2
    cap = k * entropy(F(".13") / k, 0) + F(".13") * A
    assert cap < F(".66178")
    assert cap + logs(1 + 3 * t)[1] < sigma - F(".0258")
    assert cap + 2 * rate < sigma - F(".03")
    assert F(".69076928") + 2 * rate < sigma - F(".00116")
    assert F(".69") + 2 * rate < sigma - F(".00193")
    assert (F(".2875") - F(".287")) / (1 - F(".287")) > F(1, 1500)
    assert F(".1") * (1 - entropy(theta, 0)) > F(".00110695")
    # 1/ln 2 = log_2(e). Upper bound e by summing through 1/10!
    # and a geometric tail with first term 1/11! and ratio 1/12.
    factorial = 1
    e = F(1)
    for j in range(1, 11):
        factorial *= j
        e += F(1, factorial)
    e += F(12, 11 * 11 * factorial)
    loge = logs(e)[1]
    x = F(".0306")
    assert 2 * (2 * theta - 1) ** 2 > x
    assert rate * F("1.5") / (1 - rate * F("1.5")) == F(3, 37)
    gain = rate * (logs(1 + x)[0] - F(3, 37) * x / (1 + x) * loge)
    assert gain > F(".00200056")
    # Hybrid test. Lower bounds for the gain on the fixed letters,
    # and upper bounds for the loss on the random complement.
    assert logs(theta / (1 - theta))[0] > F(".35")
    assert 4 * (4 * PU - F("2.4")) * loge < F(".72")
    assert F(".72") * F(".051") < F(".35")
    assert 2 * (1 - entropy(theta, 0)) > F(".022")
    assert F(".04") * rate == F(".002") and F(".04") - F(".022") == F(".018")
    assert F(".002") - rate * F(".018") + F(".00116") > F(".00225")
    assert 1 - F(".20925") - sigma < -F(".00118")
    assert F(".20925") + 2 * rate + F(".3") * entropy(rate / F(".3"), 0) - entropy(
        rate, 1
    ) < F(".218")
    assert (F(".002") - F(".001")) / 2 == F(".0005")
    assert F(".00199") - F(".08968") > -F(".0877")
    print(
        "Rational checks passed. Scattered test gain exceeds 0.00200056, contiguous gain exceeds 0.00110695."
    )


def nu2(x):
    assert x
    return (x & -x).bit_length() - 1


def example():
    states = []
    for start in (317999, 353435):
        x = start
        orbit = [x]
        a = 0
        for i in range(72):
            a += x % 2
            x = (3 * x + 1) // 2 if x % 2 else x // 2
            orbit.append(x)
            if i < 36:
                assert 3**a >= 2 ** (i + 1)
                r = a
            else:
                assert 3 ** (50 * a) >= 2 ** (50 * (i + 1) - 37 * 18)
        assert 5 * r < 7 * 18 and a - r >= future_threshold(18)
        states.append(orbit[36:])
    u, v = states
    assert (u[0], v[0], u[-1], v[-1]) == (435650, 1452593, 5371499, 221114)
    for j, diff in [(5, -40960), (23, 19292160)]:
        assert u[j] % 2 == 1 and v[j] % 2 == 0 and 3 * u[j] + 1 - v[j] == diff
        assert nu2(diff) == 13 and nu2(u[j + 1] - v[j + 1]) == 12
    assert sum(x % 2 == y % 2 for x, y in zip(u[:-1], v[:-1])) == 28
    assert sum(u[j] % 4 == v[j] % 4 for j in range(0, 36, 2)) == 13
    print("Verified two separated 12-bit runs and both exact terminal integers.")


def rotations():
    # Every multiset ordering of six letter weights is covered, including
    # an exact drift tie in the auxiliary case below.
    for word in product((0, 1, 2), repeat=6):
        if sum(word) < 7:
            continue
        cum = [0]
        for v in word:
            cum.append(cum[-1] + 6 * v - 7)
        start = cum.index(min(cum))
        rotated = word[start:] + word[:start]
        assert all(6 * sum(rotated[:r]) >= 7 * r for r in range(1, 7))
    rows = [
        (0, 1, 1, 3, 2, 3),
        (3, 1, 3, 2, 2, 0),
        (2, 3, 1, 1, 3, 2),
        (0, 1, 1, 3, 2, 3),
    ]
    m, b = 6, 3
    for a in range(m):
        for r in range(b + 1):
            fixed = tuple((a + i) % m for i in range(r))
            lhs = 0
            for choice in combinations(sorted(set(range(m)) - set(fixed)), b - r):
                freq = Counter(tuple(w[i] for i in fixed + choice) for w in rows)
                lhs += sum(k * k for k in freq.values())
            rhs = sum(
                comb(sum(p == q for p, q in zip(x, y)) - r, b - r)
                for x, y in product(rows, repeat=2)
                if all(x[i] == y[i] for i in fixed)
            )
            assert lhs == rhs
    print("Verified the rotation and mixed projection identities.")


def direct(m):
    # Scan the whole shell. No prefix lifting. Record the actual integer
    # states for the divisibility tests, including after every failed floor.
    rows = []
    n = heavy = passing = 0
    length = 2 * m
    for start in range(1 << m, 2 << m):
        x = start
        w = c = 0
        for j in range(length):
            if x % 2:
                w += 1
                c = 3 * c + 2**j
                x = 3 * x + 1
            x //= 2
            if 3**w < 2 ** (j + 1):
                break
        else:
            if 5 * w >= 7 * m:
                continue
            assert (x, 0) == divmod(3**w * start + c, 2**length)
            n += 1
            states = [x]
            a = 0
            kept = True
            for j in range(length):
                a += x % 2
                x = (3 * x + 1) // 2 if x % 2 else x // 2
                states.append(x)
                kept &= 3 ** (50 * (w + a)) >= 2 ** (50 * (length + j + 1) - 37 * m)
            heavy += a >= future_threshold(m)
            if kept:
                rows.append(states)
                passing += a >= future_threshold(m)
    hist = Counter()
    by_run = Counter()
    width = max(1, m // 10)
    for x in rows:
        for y in rows:
            merged = int(x[-1] == y[-1])
            a = sum(u % 2 == v % 2 for u, v in zip(x[:-1], y[:-1]))
            c = sum(x[j] % 4 == y[j] % 4 for j in range(0, length, 2))
            hist[a, c, merged] += 1
            for j in range(length - width + 1):
                if (x[j] - y[j]) % 2**width == 0:
                    by_run[j, merged] += 1
            if not merged and m <= 13:
                # Recover all agreeing positions from the initial valuation
                # and the valuation after every disagreement.
                matched = set(range(min(length, nu2(x[0] - y[0]))))
                for j in range(length):
                    if j in matched:
                        continue
                    u, v = sorted((x[j], y[j]), key=lambda w: w % 2, reverse=True)
                    assert u % 2 == 1 and v % 2 == 0
                    b = min(length - j - 1, nu2(3 * u + 1 - v) - 1)
                    matched.update(range(j + 1, j + 1 + b))
                assert a == len(matched)
                assert c == sum(
                    i in matched and i + 1 in matched for i in range(0, length, 2)
                )
    proj = {}
    for i in range(m):
        for j in range(i, m):
            freq = Counter((x[2 * i] % 4, x[2 * j] % 4) for x in rows)
            proj[i, j] = sum(v * v for v in freq.values())
    return (n, heavy, len(rows), passing), hist, by_run, proj


def cube():
    # All populations of two quaternary letters with at most four rows.
    count = 0
    for size in range(1, 5):
        for words in combinations(range(16), size):
            f = e = 0
            d = [0] * 3
            for x, y in product(words, repeat=2):
                diff = x ^ y
                a = 4 - diff.bit_count()
                c = int(diff % 4 == 0) + int(diff // 4 == 0)
                e += 41**a * 39 ** (4 - a)
                f += 43**c * 39 ** (2 - c)
                for k in range(3):
                    d[k] += 4**k * F(comb(c, k), comb(2, k))
            assert e <= f * 40**2
            assert d[0] <= d[1] <= d[2]
            assert f == sum(comb(2, k) * 39 ** (2 - k) * d[k] for k in range(3))
            count += 1
    print(
        "Checked kernel domination, thinning and monotonicity on",
        count,
        "small populations.",
    )


def grouped(name):
    rows = defaultdict(list)
    with (DATA / (name + ".csv")).open() as stream:
        for r in csv.DictReader(stream):
            rows[int(r["m"])].append(r)
    return rows


def reported(row, field, exact):
    assert abs(F(row[field]) - exact) < F(51, 10**14)


def tables():
    moments = grouped("run_moments")
    joint = grouped("run_joint")
    projections = grouped("run_projections")
    windows = grouped("run_windows")
    before = grouped("continuation_pairs")
    shells = grouped("four_block_shells")
    assert sorted(moments) == list(range(8, 35))
    assert set(moments) == set(joint) == set(projections) == set(windows)
    for m, records in moments.items():
        (row,) = records
        n, heavy, size, passed, b, merged, raw, same = map(int, list(row.values())[1:9])
        prev = shells[m][0]
        assert (n, heavy) == (int(prev["low2"]), int(prev["low_heavy"]))
        assert passed == heavy and b == (m + 19) // 20 and size <= n
        hist = Counter()
        for r in joint[m]:
            _, a, c, x, y = r.values()
            assert (x == "") == (m > 28)
            a, c, x, y = int(a), int(c), int(x or "0"), int(y)
            assert (
                2 * c <= a <= m + c
                and 0 < x + y
                and x % 2 == 0
                and (y % 2 == 0 or c == m)
            )
            assert (a, c, 0) not in hist
            hist[a, c, 0] = x
            hist[a, c, 1] = y
        assert hist[2 * m, m, 1] >= size
        assert merged == sum(v for (_, _, s), v in hist.items() if s)
        assert same == sum(comb(c, b) * v for (_, c, s), v in hist.items() if s)
        run = Counter()
        width = max(1, m // 10)
        for t, r in enumerate(windows[m]):
            _, j, k, x, y = map(int, r.values())
            assert t == j and k == width and x % 2 == 0 and (y - size) % 2 == 0
            assert 0 <= x <= size**2 - merged and size <= y <= merged
            assert size**2 <= (x + y) * 2**k
            run[t, 0], run[t, 1] = x, y
        assert len(windows[m]) == 2 * m - width + 1
        proj = {}
        for r in projections[m]:
            _, i, j, v = map(int, r.values())
            assert 0 <= i <= j < m and (i, j) not in proj and (v - size) % 2 == 0
            assert size**2 <= v * 4 ** (1 + (i != j)) and v <= size**2
            if i == j and width == 2:
                assert v == run[2 * i, 0] + run[2 * i, 1]
            proj[i, j] = v
        assert len(proj) == comb(m + 1, 2)
        assert raw == sum(v for (i, j), v in proj.items() if (i != j) == (b == 2))
        den = comb(m, b) * n**2
        normalized = F(4**b * raw, comb(m, b) * size**2)
        reported(row, "D_eligible", F(4**b * raw, den))
        reported(row, "D_retained", normalized)
        assert abs(float(row["rate_retained"]) - log2(normalized) / m) < 5.1e-13
        if m <= 28:
            assert sum(hist.values()) == size**2
            for r in before[m]:
                _, a, x, y = map(int, r.values())
                assert [sum(hist[a, c, s] for c in range(m + 1)) for s in (0, 1)] == [
                    x,
                    y,
                ]
            marks = [
                F(
                    4**t * sum(comb(c, t) * v for (_, c, _), v in hist.items()),
                    comb(m, t) * n * n,
                )
                for t in range(m + 1)
            ]
            assert all(x <= y for x, y in pairwise(marks))
            assert all(
                marks[t]
                == F(
                    4**t * sum(v for (i, j), v in proj.items() if (i == j) == (t == 1)),
                    comb(m, t) * n * n,
                )
                for t in (1, 2)
            )
            e = F(
                sum(41**a * 39 ** (2 * m - a) * v for (a, _, _), v in hist.items()),
                40 ** (2 * m) * n * n,
            )
            f = F(
                sum(43**c * 39 ** (m - c) * v for (_, c, _), v in hist.items()),
                40**m * n * n,
            )
            assert (
                e
                <= f
                == sum(comb(m, t) * 39 ** (m - t) * marks[t] for t in range(m + 1))
                / 40**m
            )
            band = F(
                4**b
                * sum(
                    comb(c, b) * v
                    for (_, c, s), v in hist.items()
                    if not s and 287 * m < 1000 * c < 870 * m
                ),
                den,
            )
            for col, value in [("E_binary", e), ("F_quaternary", f), ("D_band", band)]:
                reported(row, col, value)
        else:
            assert not any(row[k] for k in ("E_binary", "F_quaternary", "D_band"))
        if m <= 15:
            counts, reference, by_run, cross = direct(m)
            assert counts == (n, heavy, size, passed)
            assert hist == reference and run == by_run and proj == cross
        if m == 34:
            assert (n, size, merged) == (19003889, 18607436, 526412930)
            assert len(proj) - m == 561 and raw == 12141782927270310
            assert logs(normalized)[1] / m < F(".0000065")
            assert same == 40125106790
            values = {
                (i, j): F(16 * v, size * size) for (i, j), v in proj.items() if i < j
            }
            one = max(
                sum(v for ij, v in values.items() if i in ij) / (m - 1)
                for i in range(m)
            )
            two = max(values[tuple(sorted((i, (i + 1) % m)))] for i in range(m))
            for ratio, display in [
                (normalized, "1.000153175"),
                (one, "1.000164162"),
                (two, "1.000175759"),
                (max(values.values()), "1.000178475"),
            ]:
                assert abs(ratio - F(display)) < F(5, 10**10)
            assert max((v, i, j) for (i, j), v in proj.items() if i < j)[1:] == (4, 22)
            assert (
                max((run[t, 0] + run[t, 1], t) for t in range(2 * m - width + 1))[1]
                == 43
            )
    print(
        "Direct integer scans through m=15, both histograms through 28, projections and contiguous runs through 34 passed."
    )


def sample(path):
    for name in FILES:
        with (DATA / f"run_{name}.csv").open() as f:
            expected = [
                line
                for line in f
                if line.startswith("m,") or int(line.split(",")[0]) <= 18
            ]
        assert (path / f"run_{name}.csv").read_text().splitlines(
            keepends=True
        ) == expected
    print("Small compiled scan matched all four committed tables.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sample", type=Path)
    args = ap.parse_args()
    if args.sample:
        sample(args.sample)
    else:
        certificate()
        example()
        rotations()
        cube()
        tables()
