"""Exact checks of the Johnson calculations. Run from the repository root."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb

from johnson_data import cells, read, summarize, window
from johnson_lp import multiplicity, rates, solve, spectrum
from post_mark import complete, half_cut, high_cut
from post_mark_bounds import hi, lo


def constants():
    z = F(3, 25)
    t0, t1 = 2 / hi(3) - F(".7"), 2 / lo(3) - F(".7")

    def phi(w, a, f, g):
        return 2 * w * f(1 + a) + 2 * (1 - w) * f(1 - a) - g(1 + a * a / z)

    l = F(".013")
    r0 = phi(t0, l, lo, hi)
    r1 = phi(t1, l, hi, lo)
    assert F(".0023667682690") < r0 < r1 < F(".0023667682691")
    a0, a1 = F(".01327507537724"), F(".01327507537725")
    mu = 2 * t0 - 1
    assert (1 + z) * a0 < mu * (z + a0 * a0)
    assert (1 + z) * a1 > (2 * t1 - 1) * (z + a1 * a1)
    g0 = phi(t0, a0, lo, hi)
    g1 = 2 * t1 * hi(1 + a1) + 2 * (1 - t1) * hi(1 - a0) - lo(1 + a0 * a0 / z)
    assert F(".0023677828870") < g0 < g1 < F(".0023677828872")
    assert F(".0000010146") < g0 - r1 and g1 - r0 < F(".0000010147")
    assert 2 * lo((1 + a0) / (1 - a0)) > F(".0766")
    assert 4 * z / ((1 + z) * F(".6932")) > F(".618")

    def saddle(x, w):
        return 4 * w * (1 - w) - 2 * x - 4 * z * x * x / (1 - z) ** 2

    assert saddle(F(".433977942785"), t1) > 0 > saddle(F(".433977942786"), t0)
    # Comparison for forecast 2 at b=24.
    assert 0 < 48 * (r0 + F(".075") * (F(14, 24) - t1))
    assert 48 * (r1 + F(".075") * (F(14, 24) - t0)) < lo(F(3, 2))
    # Large total Johnson degrees. Also check the false-join exclusions.
    for cap, degree in [(".207991", ".136"), (".434403", ".210")]:
        assert 1 + F(cap) - F(".79193428") + F(degree) * hi(z) < F(".000102")
    assert F(".608") + hi(1 + z) < F(".79193428")

    def h(x, log=hi):
        return -x * log(x) - (1 - x) * log(1 - x)

    assert h(t1) > F(".98893")
    assert h(F(1, 8), lo) + hi(1 + z) < F(".79193428")
    # Sparse selectors at one even degree.
    assert mu - F(".001") / F(".115") > F(".115")
    assert F(".064") - F(".001") / F(".032") > F(".032")
    H = h(F(".001"))
    assert (H + h(F(".532")) - 1) / 2 > F(".004225")
    b = -F(".001") * lo(F(".115"))
    assert b < F(".003120295") and 2 * (H - b) > F(".0165749")
    print("Forecast 1 and analytic rate enclosures verified")


@lru_cache(None)
def matrix(b, w):
    P = [
        [
            F(spectrum(b, w, k, t), comb(w, t) * comb(b - w, t))
            for t in range(min(w, b - w) + 1)
        ]
        for k in range(min(w, b - w) + 1)
    ]
    return P


def check_transforms():
    # Orthogonality, per-window formula, then positivity on each empirical cell.
    for b in range(1, 25):
        for w in range(b // 2 + 1):
            A = matrix(b, w)
            weights = window(b, w, -1, -1)
            for i, u in enumerate(A):
                for j, v in enumerate(A[: i + 1]):
                    assert sum(a * c * d for a, c, d in zip(u, v, weights)) == (
                        F(comb(b, w), multiplicity(b, i)) if i == j else 0
                    )
    checked = 0
    shell = {int(r["m"]): r for r in read("shells")}
    counts = Counter()
    for (m, side, group, w1, w2, code), n, h in cells():
        counts[m, side, group] += n
        if n == 1:
            continue
        P = matrix(m // 2, w1)
        Q = matrix(m // 2, w2)
        for a in P:
            for b in Q:
                assert n + sum(p * a[i] * b[j] for (i, j), (p, s) in h.items()) >= 0
        checked += 1
    for (m, side, group), n in counts.items():
        assert n == int(shell[m][side])
    print(checked, "nontrivial cells checked with original diagonals")


def check_moments():
    # Independently test the moment comparison in all three nonempty subsets
    # of the two windows on every cell, restoring the diagonal first.
    for label, n, h in cells():
        if n == 1:
            continue
        m, _, _, w1, w2, _ = label
        q = F(121, 196)
        v = F(3, 4)
        x, y = window(m // 2, w1, -1, -1), window(m // 2, w2, -1, -1)

        def Z(a, v):
            return sum(c * v**i for i, c in enumerate(a))

        def mass(r, s, h=h, n=n):
            return n + sum(p * r**i * s**j for (i, j), (p, _) in h.items())

        base = mass(q, q)
        zx, zy = Z(x, q), Z(y, q)
        for a, b in [(q, v), (v, q), (v, v)]:
            assert mass(a, b) * zx * zy <= base * Z(x, a) * Z(y, b)
    print("Moment comparison verified at q'=3/4")


def sparse_check():
    # Independent binomial evaluation of the sparse polynomials.
    for n in (2000, 4000, 8000):
        j = 2 * (n // 2000)
        cutoff = n - half_cut(n)
        for a in range(n + 1):
            val = F(
                sum((-1) ** i * comb(a, i) * comb(n - a, j - i) for i in range(j + 1)),
                comb(n, j),
            )
            xi = F(abs(n - 2 * a), n)
            if xi >= F(".064"):
                assert val >= 0
            if min(a, n - a) <= cutoff:
                assert val >= F(".115") ** j


def check_local():
    for b in range(2, 8):
        words = defaultdict(list)
        for x in range(1 << b):
            for v in range(6):
                n = x + (v << b)
                y = n
                bits = 0
                for i in range(b):
                    bits += (y % 2) << i
                    y = (3 * y + 1) // 2 if y % 2 else y // 2
                words[bits.bit_count(), n % 6, y % 6].append(bits)
        for (w, r, s), words0 in words.items():
            hist = Counter((x ^ y).bit_count() // 2 for x in words0 for y in words0)
            assert window(b, w, r, s) == tuple(
                hist[i] for i in range(min(w, b - w) + 1)
            )


def real(n, m):
    # Unchunked recurrence, keeping exact intermediate integers.
    x = n
    w = 0
    for i in range(2 * m):
        w += x % 2
        x = (3 * x + 1) // 2 if x % 2 else x // 2
        assert 3**w >= 1 << (i + 1)
    assert 5 * w < 7 * m
    a = word = 0
    safe = True
    states = []
    for i in range(2 * m + 1):
        if 3 ** (50 * (w + a)) << (37 * m) < 1 << (50 * (2 * m + i)):
            safe = False
        states.append((x, 20 * a >= 11 * i))
        if i == 2 * m:
            break
        word |= (x % 2) << i
        a += x % 2
        x = (3 * x + 1) // 2 if x % 2 else x // 2
    if a < high_cut(m):
        return None
    assert safe
    offset = 0 if (word % 2**m).bit_count() >= half_cut(m) else m
    x = (word >> offset) % 2**m
    first, second = x % 2 ** (m // 2), x >> (m // 2)
    code = sum((states[offset + i * m // 2][0] % 6) * 6 ** (2 - i) for i in range(3))
    return ("V" if offset else "U", first.bit_count(), second.bit_count()), (
        first,
        second,
        code,
        states,
    )


def verify_census():
    shells = {int(row["m"]): row for row in read("shells")}
    results = {}
    with open("data/post_mark_short.csv") as prior:
        old = {int(row["m"]): row for row in csv.DictReader(prior)}
    for m, summary in shells.items():
        r = int(summary["active_radius"])
        t = int(summary["terminal_radius"])
        assert r**100 <= 2 ** (37 * m) < (r + 1) ** 100
        assert t**250 <= 2 ** (99 * m) < (t + 1) ** 250
        if m in old:
            for key in ["N", "B"]:
                assert summary[key] == old[m][key]
        if m > 22:
            continue
        G = defaultdict(list)
        total = Counter()
        for n, y, w in complete(m):
            total["N"] += 1
            record = real(n, m)
            if record is None:
                continue
            key, row = record
            assert row[-1][0][0] == y
            G[key].append(row)
            total["sum_n_H"] += n
            total["sum_Y_H"] += y
            total["sum_Z_H"] += row[-1][-1][0]
            total[key[0]] += 1
            total["B"] += 1
            total["H"] += 1
        for name, n in total.items():
            assert n == int(summary[name])
        for (side, w1, w2), g in G.items():

            def label(code, m=m, side=side, w1=w1, w2=w2):
                return m, side, ("J" if code == -1 else "Q"), w1, w2, code

            for code, count in [(-1, len(g)), *Counter(row[2] for row in g).items()]:
                hist = defaultdict(lambda: [0, 0])
                hist[0, 0] = [0, 0]
                results[label(code)] = count, hist
            for (a, b, c, X), (d, e, f, Y) in combinations(g, 2):
                keep = abs(X[-1][0] - Y[-1][0]) > t and all(
                    not (s and u) or abs(x - y) > r for (x, s), (y, u) in zip(X, Y)
                )
                for code in [-1, c] if c == f else [-1]:
                    hist = results[label(code)][1]
                    i, j = (a ^ d).bit_count() // 2, (b ^ e).bit_count() // 2
                    hist[i, j][0] += 2
                    hist[i, j][1] += 2 * keep
    for label, n, h in cells():
        if label[0] > 22:
            continue
        count, hist = results.pop(label)
        assert count == n and h == {k: tuple(v) for k, v in hist.items()}
    assert not results
    print("All pairs through m=22 verified by direct comparisons")


def compare(name, rows):
    assert list(read(name)) == [{k: str(v) for k, v in r.items()} for r in rows]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    constants()
    check_local()
    verify_census()
    check_transforms()
    check_moments()
    sparse_check()
    compare("rates", rates())
    rows, forecast = summarize()
    compare("means", rows)
    assert all(forecast)
    opt = solve()
    compare("lp", opt)
    cases = {(r["permille"], r["side"]): r for r in opt if r["b"] == 24}
    for s in "UV":
        r = cases[600, s]
        assert F(r["min_raw"]) < F(".99") and F(r["max_raw"]) > 2
    assert F(cases[792, "U"]["max_raw"]) < 2 < F(cases[600, "U"]["max_raw"])
    print("56 rational optima and all five forecasts verified.")
