"""Independent orbit, pair and reference checks for intermediate agreement."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory

import intermediate as study
import intermediate_local as local
import intermediate_spectrum as spectrum
from check_address_population import direct
from check_shared import PL, PU, entropy, logs


def read(name):
    with (study.DATA / f"{name}.csv").open() as f:
        return list(csv.DictReader(f))


def check_orbits():
    small = (8, 11, 12, 13, 16, 17)
    cells = study.read_hist(study.census(small + (20,)))
    for m in small:
        k = next(t for t in range(2 * m + 1) if 3 ** (5 * t + 7 * m) >= 2 ** (20 * m))
        groups = defaultdict(list)
        N = B = 0
        for n in range(1 << m, 2 << m):
            values = direct(m, n)
            if not values:
                continue
            high, _, _, _, _, states, odd = values
            N += 1
            B += high
            letters = [
                (states[2 * m + i] & 1, states[2 * m + i + 1] & 1)
                for i in range(0, 2 * m, 2)
            ]
            for j in range(8):
                i = 2 * m + m * j // 4
                width = m * (j + 1) // 4 - m * j // 4
                if odd[i] - odd[2 * m] + 4 * m - i < k:
                    continue
                outside = tuple(
                    x
                    for t, x in enumerate(letters)
                    if 2 * m + 2 * t + 1 < i or 2 * m + 2 * t >= i + width
                )
                groups[j, states[i] % (1 << width)].append((n, states[4 * m], outside))
        for j in range(8):
            count = defaultdict(Counter)
            sizes = []
            for (u, r), g in groups.items():
                if j != u:
                    continue
                sizes.append(len(g))
                for (x, z, s), (y, v, t) in combinations(g, 2):
                    a = sum(b == c for b, c in zip(s, t))
                    near = abs(x - y) ** 100 <= 2 ** (47 * m)
                    end = abs(z - v) ** 4 <= 2**m
                    for flag, val in (
                        ("pairs", True),
                        ("near_start", near),
                        ("near_end", end),
                        ("both", near and end),
                        ("far", not near and not end),
                    ):
                        count[a][flag] += 2 * int(val)
            for a, row in enumerate(cells[m, j]):
                assert [row[k] for k in ("N", "B", "viable", "peak")] == [
                    N,
                    B,
                    sum(sizes),
                    max(sizes, default=0),
                ]
                assert all(
                    row[k] == count[a][k]
                    for k in ("pairs", "near_start", "near_end", "both", "far")
                )
    compare_old(cells, (20,))
    print(
        "Direct integer orbits, alignment, distance tests and previous m=20 counts passed."
    )


def compare_old(cells, shells):
    old = read("address_population_pairs")
    for row in old:
        m, j, a = map(int, (row["m"], row["block"], row["A"]))
        if m not in shells:
            continue
        for k in ("pairs", "far", "outside"):
            assert cells[m, j][a][k] == int(row[k]), (m, j, a, k)


def direct_law(m, j):
    """Prefix transfer count. No use of moment inversion."""
    left, width, L = study.mask_weights(m, j)
    k = study.threshold(m)
    r = k + left - 2 * m
    terms = Counter({(0, 0, 0): 1})
    for _ in range(left // 2):
        nxt = Counter()
        for (u, v, a), n in terms.items():
            for x, y in product(range(4), repeat=2):
                nxt[
                    min(u + x.bit_count(), max(r, 0)),
                    min(v + y.bit_count(), max(r, 0)),
                    a + (x == y),
                ] += n
        terms = nxt
    prefix = Counter()
    for (u, v, a), n in terms.items():
        for x, y in product(range(1 + (left % 2)), repeat=2):
            if min(u + x, v + y) >= r:
                prefix[a] += n
    for _ in range((2 * m - left - width) // 2):
        new = Counter()
        for a, n in prefix.items():
            new[a + 1] += n
            new[a] += 3 * n
        prefix = new
    return [prefix[a] for a in range(L + 1)]


def check_models():
    for m in (8, 11, 17, 20, 24, 28, *study.FRESH):
        for j in range(8):
            v, f = study.reference(m, j)
            assert direct_law(m, j) == v
            b = (m + 19) // 20
            L = len(v) - 1
            for a, n in enumerate(f):
                shifted = (
                    Q(comb(L - b, a - b) * 3 ** (L - a), 4 ** (L - b)) if a >= b else 0
                )
                assert n * study.weight(m, L, a) / sum(f) == shifted
    print(
        "Conditional model checked by direct transfer counts and the uniform model by binomial shift."
    )


def check_published():
    raw = (study.DATA / "intermediate_pairs.csv").read_text()
    fresh = study.read_hist(raw)
    assert tuple(fresh) == tuple(product(study.FRESH, range(8)))
    old = defaultdict(list)
    for r in read("address_population_bins"):
        if r["m"] == "32":
            old[int(r["block"])].append(int(r["viable"]))
    for (m, j), cells in fresh.items():
        for i, r in enumerate(cells):
            assert r["A"] == i
            assert (
                0 <= r["far"] <= r["pairs"]
                and r["far"] == r["pairs"] - r["near_start"] - r["near_end"] + r["both"]
            )
            assert 0 <= r["both"] <= min(r["near_start"], r["near_end"])
            assert all(
                r[k] % 2 == 0
                for k in ("pairs", "near_start", "near_end", "both", "far")
            )
            assert all(
                r[k] == cells[0][k] for k in ("N", "B", "outside", "viable", "peak")
            )
        if m == 32:
            h = old[j]
            assert sum(r["pairs"] for r in cells) == sum(c * (c - 1) for c in h)
            assert (max(h), sum(h)) == (cells[0]["peak"], cells[0]["viable"])
            assert (cells[0]["N"], cells[0]["B"]) == (5494465, 1051249)
    summary, laws = study.evaluate(raw)
    for line in summary:
        m, j = line["m"], line["block"]
        # Check both endpoints with integer ceilings, independent of the filter.
        a0, a1 = (32 * m + 124) // 125, (149 * m + 199) // 200
        cell = fresh[m, j]
        total = sum(
            z["far"] * study.weight(m, z["outside"], z["A"]) for z in cell[a0:a1]
        )
        assert line["K_central"] == total * 2 ** cell[0]["length"] / line["N"] ** 2
        assert 0 <= line["K_central"] <= line["K_mid"] <= line["K_all"]
    assert [[str(x) for x in row] for row in laws] == [
        list(r.values()) for r in read("intermediate_reference")
    ]
    assert [
        {k: str(float(v) if isinstance(v, Q) else v) for k, v in line.items()}
        for line in summary
    ] == read("intermediate_blocks")
    assert all(all(row) for row in study.predictions(summary))
    study.exploratory(summary)
    print(
        "Published histograms and normalized estimates passed, including the earlier m=32 bins."
    )


def check_spectrum():
    raw = (study.DATA / "intermediate_spectrum.csv").read_text()
    rows = spectrum.summary(raw)
    assert [
        {k: str(float(v) if isinstance(v, Q) else v) for k, v in line.items()}
        for line in rows
    ] == read("intermediate_energy")
    hist = study.read_hist((study.DATA / "intermediate_pairs.csv").read_text())
    observed = {
        (r["m"], r["block"]): r["K_all"]
        for r in study.evaluate((study.DATA / "intermediate_pairs.csv").read_text())[0]
    }
    bins = defaultdict(list)
    for line in read("address_population_bins"):
        bins[int(line["m"]), int(line["block"])].append(int(line["viable"]))
    totals = {
        int(r["m"]): (int(r["N"]), int(r["B"]))
        for r in read("address_population_shells")
    }
    count = Counter()
    for line in read("intermediate_spectrum"):
        m, j, N, B, s, _p, _u, n, total, sq = map(int, line.values())
        _a, q, L = study.mask_weights(m, j)
        count[m, j, s] += n
        assert sq * n >= total**2
        if m in totals:
            assert totals[m] == (N, B)
        if m in study.FRESH:
            assert (N, B) == tuple(hist[m, j][0][c] for c in ("N", "B"))
        if s == 0 and m in totals:
            old = bins[m, j]
            assert len(old) == n and sum(old) == total and sum(x * x for x in old) == sq
    assert len(rows) == 8 * len(spectrum.SPECTRUM)
    for row in rows:
        m, j = row["m"], row["block"]
        _a, q, L = study.mask_weights(m, j)
        for r in range(3):
            assert count[m, j, r] == comb(L, r) * 3**r * 2**q
        if (m, j) in observed:
            assert row["K_all"] == observed[m, j]
        v, _ = study.reference(m, j)
        model = (
            spectrum.coefficient(m, j, 0, 0) ** 2
            * sum(study.weight(m, L, i) * z for i, z in enumerate(v))
            / sum(v)
        )
        assert model == row["fair"] <= 1
        assert row["discrepancy"] == row["D0"] + row["D1"] + row["D2"]
        assert (row["K_all"] + model - row["discrepancy"]) ** 2 <= 4 * row[
            "K_all"
        ] * model
    # Compare all signed sums on one unaligned shell to ordinary row loops.
    check_small_spectrum()
    print(
        "Walsh sums, energy identities and comparison with both earlier censuses passed."
    )


def check_small_spectrum():
    m = 21
    # Construct S on the first m bits by branching directly on their parities.
    starts = []

    def rec(t, n, y, w):
        if t == m:
            n += 1 << m
            x = n
            v = 0
            for h in range(2 * m):
                v += x & 1
                if 3**v < 2 ** (h + 1):
                    return
                x = (3 * x + 1 if x & 1 else x) // 2
            if 5 * v >= 7 * m:
                return
            word = 0
            for h in range(2 * m):
                word |= (x & 1) << h
                x = (3 * x + 1 if x & 1 else x) // 2
            starts.append(word)
            return
        for b in range(2):
            z = y + b * 3**w
            r = w + (z & 1)
            if 3**r >= 2 ** (t + 1):
                rec(t + 1, n + (b << t), (3 * z + 1 if z & 1 else z) // 2, r)

    rec(0, 0, 0, 0)
    actual = {}
    with TemporaryDirectory() as folder:
        raw, pooled, cells = (Path(folder) / s for s in ("raw", "pooled", "cells"))
        pooled.write_text(spectrum.census((m,), raw))
        local.compress(raw, cells, pooled)
        with cells.open() as stream:
            by_word = {
                (int(z["block"]), int(z["word"])): int(z["scaled"])
                for z in csv.DictReader(stream)
            }
        data = pooled.read_text()
    for row in csv.DictReader(data.splitlines()):
        _, j, N, _B, s, p, u, *values = map(int, row.values())
        assert len(starts) == N
        actual[j, s, p, u] = values
    for j in (0, 3, 7):
        left, q, _L = study.mask_weights(m, j)
        prefix = (1 << left) - 1
        words = [
            x
            for x in starts
            if (x & prefix).bit_count() + 2 * m - left >= study.threshold(m)
        ]
        bins = defaultdict(list)
        for x in words:
            bins[(x >> left) % 2**q].append(x)
        indices = [i for i in range(m) if 2 * i + 1 < left or 2 * i >= left + q]
        expected = defaultdict(lambda: [0, 0, 0])
        for r in range(3):
            for chosen in combinations(indices, r):
                post = sum(2 * i >= left + q for i in chosen)
                for letters in product((1, 2, 3), repeat=r):
                    mask = sum(a << (2 * i) for i, a in zip(chosen, letters))
                    u = (mask & prefix).bit_count()
                    h = expected[j, r, post, u]
                    h[0] += 1 << q
                    for g in bins.values():
                        z = sum(1 - 2 * ((x & mask).bit_count() % 2) for x in g)
                        h[1] += z
                        h[2] += z * z
        assert expected == {
            key: values for key, values in actual.items() if key[0] == j
        }
        # Independently recover each local discrepancy by counting lists of
        # two letters, without any sign transform or moment inversion.
        N = len(starts)
        r = study.threshold(m) - 2 * m + left
        a, K, L, b, offset = local.constants(m, j)
        assert (a, K, L, b) == (left, 2**q, len(indices), 2)
        fair = study.tail(left, r)
        sizes = [len(bins[x]) for x in range(K)]
        direct_sq = [0] * K
        baseline = 0
        for u, v in combinations(indices, 2):
            prior = 2 * sum(2 * i < left for i in (u, v))
            law = []
            for z in range(16):
                w = (z % (1 << prior)).bit_count()
                law.append((1 << prior) * study.tail(left - prior, r - w))
            baseline += max(law) - fair
            for x, g in bins.items():
                hist = Counter((n >> (2 * u) & 3) + 4 * (n >> (2 * v) & 3) for n in g)
                for z in range(16):
                    # Center by the constant component as well.
                    delta = (K << left) * (16 * hist[z] - sizes[x]) - N * (
                        law[z] - fair
                    )
                    direct_sq[x] += delta * delta
        assert offset == Q(baseline, (1 << left) * comb(L, 2))
        assert direct_sq == [16 * by_word[j, x] for x in range(K)]


def check_local():
    rows = local.summarize()
    assert [{k: str(v) for k, v in row.items()} for row in rows] == read(
        "intermediate_screen"
    )
    spec = spectrum.summary((study.DATA / "intermediate_spectrum.csv").read_text())
    energy = {(row["m"], row["block"]): row["D1"] + row["D2"] for row in spec}
    lookup = {(row["m"], row["block"]): row for row in rows}
    assert set(lookup) == set(energy)
    totals = Counter()
    # Verify every upper certificate by a rational square comparison.
    for row in read("intermediate_local"):
        m, j, _x, n, v = map(int, row.values())
        a, q, L, b, offset = local.constants(m, j)
        result = lookup[m, j]
        N = result["N"]
        d = Q(v, comb(L, b) * (N << a) ** 2)
        totals[m, j] += d / q
        margin = Q(result["degree_up"], local.SCALE) - offset - Q(q * n, N)
        assert margin >= 0 and margin**2 >= (4**b - 1) * d
    assert totals == energy
    print(
        "Individual words reproduce the pooled nonconstant discrepancy. All degree certificates passed."
    )


def check_rates():
    m = Q
    sigma = m(".79193428")
    F = m(".61")
    L = m(".875")
    r = m(".05")
    theta = 2 * PL - m(".7")
    lo, hi = logs(3)
    assert PL < 1 / hi < 1 / lo < PU
    assert m("1.4") * hi - 1 < 2 * F
    # Four-point entropy inequality and the two kernel bounds. ln 2
    # is enclosed by the positive series 2 atanh(1/3).
    a = sum(2 * Q(1, 3) ** (2 * k + 1) / (2 * k + 1) for k in range(20))
    assert a > m(".693147")
    assert 1 < lo * a < hi * (a + Q(1, 3) ** 40) < m("1.098613")
    for z, eta in [(m(".088"), m(".14745")), (m(".919"), m(".94094"))]:
        rho = (1 - z) / (1 + 3 * z)
        assert logs(rho)[1] / m("1.098613") < logs((1 - eta) / (1 + eta))[0]
        exponent = F * logs(1 + 3 * z)[1] - eta * (2 * F - sigma) - sigma + m(".35")
        if z == m(".088"):
            d = m(".087")
            assert -logs(z)[1] * a > r / (L - d)
            exponent += r * logs(1 - d / L)[1] - d * logs(z)[0]
            assert exponent < -m(".00137")
        else:
            exponent += (L - r) * logs((L - r) / (L * z))[1] + r * logs(
                r / (L * (1 - z))
            )[1]
            assert exponent < m(".32547")
    # Hypergeometric lower bound with rounded selected fraction .662.
    t = m(".22")
    k = r * m(".662")
    # The entropy expression is increasing in the fraction of heavy
    # letters below k/r, so its lower endpoint suffices.
    assert theta < 2 * PU - m(".7") < k / r
    mu = L * theta * entropy(k / (L * theta), 1) + L * (1 - theta) * entropy(
        (r - k) / (L * (1 - theta)), 1
    )
    mu += k * logs(1 + t)[0] + (r - k) * logs(1 - t)[0] - L * entropy(r / L, 0)
    assert mu > m(".0018436")
    assert 2 * m(".0018436") - r * logs(1 + t * t / 2)[1] > m(".0019623")
    assert 2 * L * logs(1 + 2 * t * r / ((L - r) * (1 - t)))[1] < m(".085")
    assert logs(theta / (1 - theta))[0] > m(".35")
    assert m(".25") * m(".35") > m(".085") / 7
    assert m(".002767") + m(".0019623") > m(".004729")
    assert (1 - entropy(theta, 0)) / 4 > m(".002767")
    assert m(".35") * (1 - entropy(2 * PU - m(".7"), 1)) < m(".00387435")
    assert m(".247233") + m(".4415") + 2 * r < m(".7888")
    assert sigma - m(".7888") == m(".00313428")
    assert m(".004729") - m(".00159") >= m(".00313428")
    x = m(".745")
    assert 2 * r + x * entropy(r / x, 0) - L * entropy(r / L, 1) < m(".088023")
    assert m(".25") + m(".088023") - m(".00159") == m(".336433")
    assert sigma - m(".336433") == m(".45550128")
    assert sigma - m(".6888") - m(".00313428") - m(".088023") == m(".011977")
    k0 = 3 * lo / 2
    assert L - (m(".4415") - F * (2 - 3 * k0 / 4)) / k0 < m(".745")
    assert L / 4 + 3 * r / 4 > m(".256")
    print("Rational enclosures passed for all rates, slopes, and band endpoints.")


if __name__ == "__main__":
    check_rates()
    check_orbits()
    check_models()
    check_published()
    check_spectrum()
    check_local()
