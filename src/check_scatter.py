"""Independent integer checks for the short-run estimates and paired counts."""

import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from math import comb
from pathlib import Path

from check_increments import DATA
from check_shared import PL, entropy, logs
from four_block import future_threshold
from scatter import DRAW, FILES, SAMPLES, SHELLS, count, limits, unranker


def certificate():
    # The first f letters determine the whole quotient.
    length = F(".61")
    assert F("1.4") * logs(3)[1] - 1 < 2 * length
    rate = length * (logs(24)[1] + 28 * entropy(F(".014") / length, 0))
    assert rate < F("5.491") < 8 * F(".69")
    # Few long runs and a positive density of hits under completion.
    a = F(".007") - F(2, 4000) - F(".00002")
    assert a > F(".006")
    assert F(".006") * F(".01") / 2 > F(".00002")
    union = length * entropy(F(".0012") / length, 0)
    assert union < F(".01252")
    assert union + 2 * (length - F(".28")) < F(".673")
    assert union + F(".04") * logs(F(".67"))[1] < -F(".01059")
    assert length - 2 * 25 * F(".0006") > F(".28")
    assert F(2, 4000) + F(".00002") < F(".0006")
    # Original-shell spacing, merge and removal costs.
    assert F(".740004") * F(".933472") < F(".690774")
    assert max(F(".690774"), F(".69"), F(".66178"), F(".673")) + F(".1") - F(
        ".79193428"
    ) < -F(".00116")
    z = 4 * PL - F("2.4")
    assert F(".2875") + (z - F(".05")) ** 2 / F("1.9") > F(".29036")
    assert F(".00116") + F(".0011") > F(".00225")
    print(
        "Certified quotient length, eight-row rate, dispersion, hits and removal constants."
    )


def order(m):
    return sorted(range(m), key=lambda i: (i % 25, i))


def grid():
    for m in list(range(25, 220)) + [500, 501, 514, 617, 1007]:
        pi = order(m)
        for i in range(m):
            selected = (pi + pi)[i : i + (m + 24) // 25]
            assert set(range(m // 25)) <= {v // 25 for v in selected}
    # Agreement runs of letters are exactly the nonempty groups obtained
    # by selecting all aligned two-bit observations on maximal bit runs.
    for t in range(1, 7):
        for bits in product((0, 1), repeat=2 * t):
            labels = []
            k = -1
            for i, e in enumerate(bits):
                if e and (not i or not bits[i - 1]):
                    k += 1
                if i % 2 and e and bits[i - 1]:
                    labels.append((i // 2, k))
            assert all((i + 1 == j) == (a == b) for (i, a), (j, b) in pairwise(labels))
    print(
        "Checked cyclic column coverage and the run convention for every word through 12 bits."
    )


def path(n, L):
    vals = [n]
    w = 0
    for _ in range(L):
        x = vals[-1]
        w += x & 1
        vals.append((3 * x + 1) // 2 if x & 1 else x // 2)
    return vals, w


def ranks():
    for m in SHELLS + SAMPLES:
        a, _ = limits(m)
        size, at = unranker(m, a)
        test = (
            range(size)
            if m <= 16
            else sorted({size * j // 53 for j in range(53)} | {size - 1})
        )
        previous = ()
        for rank in test:
            n, w, y = at(rank)
            assert 2**m <= n < 2 ** (m + 1)
            seq, v = path(n, m)
            bits = tuple(x % 2 for x in seq[:-1])
            assert bits > previous and w == v and y == seq[-1]
            previous = bits
            assert all(3 ** sum(bits[:i]) >= 2**i for i in range(1, m + 1))
        if m <= 16:
            count = 0
            for n in range(2**m, 2 ** (m + 1)):
                vals, _ = path(n, m)
                w = 0
                for i, x in enumerate(vals[:-1], 1):
                    w += x % 2
                    if 3**w < 2**i:
                        break
                else:
                    count += 1
            assert count == size
    print("Checked lexicographic ranks, actual integer lifts and prefix counts.")


def read(base, name):
    with (base / f"{name}.csv").open() as file:
        return list(csv.DictReader(file))


def direct(m):
    # Enumerate starts and scan actual terminal states. For every pair
    # enumerate subsets of its common positions, without a run polynomial.
    rows = []
    e = b = 0
    for n in range(2**m, 2 ** (m + 1)):
        seq, w = path(n, 2 * m)
        if 5 * w >= 7 * m:
            continue
        if any(3 ** sum(z % 2 for z in seq[:i]) < 2**i for i in range(1, 2 * m + 1)):
            continue
        e += 1
        tail, u = path(seq[-1], 2 * m)
        passing = u >= future_threshold(m)
        b += passing
        if all(
            3 ** (50 * (w + sum(z % 2 for z in tail[:i])))
            >= 2 ** (50 * (2 * m + i) - 37 * m)
            for i in range(1, 2 * m + 1)
        ):
            rows.append((tail, passing))
    hits = Counter()
    fixed = Counter()
    masks = [(m + 19) // 20, 4, 6]
    # Positions selected in the first r slots of a cyclic order.
    pi = order(m) * 2
    prefixes = {(s, r): set(pi[s : s + r]) for s in range(m) for r in range(7)}
    for (u, p), (v, q) in product(rows, repeat=2):
        same = int(u[-1] == v[-1])
        runs = {}
        number = 0
        for j in range(2 * m):
            if (u[j] - v[j]) % 2:
                number += 1
            if j % 2 == 0 and (u[j] - v[j]) % 4 == 0:
                runs[j // 2] = number
        for k in masks:
            for choice in combinations(runs, k):
                h = len({runs[i] for i in choice})
                hits[k, h, 0] += 1
                hits[k, h, 1] += same
                hits[k, h, 2] += p and q
                hits[k, h, 3] += same and p and q
            for (s, r), pref in prefixes.items():
                if r <= k and pref <= runs.keys() and len(runs) >= k:
                    t = comb(len(runs) - r, k - r)
                    fixed[k, s, r, 0] += t
                    fixed[k, s, r, 1] += t * same
    return [e, len(rows), b, sum(p for _, p in rows)], hits, fixed


def tables():
    old = {int(d["m"]): d for d in read(DATA, "run_moments")}
    hist = defaultdict(Counter)
    for d in read(DATA, "run_joint"):
        m = int(d["m"])
        if m not in SHELLS:
            continue
        c = int(d["equal_blocks"])
        hist[m][c, 0] += int(d["distinct_terminal"]) + int(d["same_terminal"])
        hist[m][c, 1] += int(d["same_terminal"])
    files = {tag: read(DATA, "scatter_" + tag) for tag in FILES}
    shells = {int(d["m"]): d for d in files["shells"]}
    assert tuple(shells) == SHELLS + SAMPLES
    runs = {
        (int(d["m"]), int(d["k"]), int(d["hits"])): list(map(int, list(d.values())[3:]))
        for d in files["runs"]
    }
    splits = {
        (int(d["m"]), int(d["k"]), int(d["start"]), int(d["fixed"])): list(
            map(int, list(d.values())[4:])
        )
        for d in files["splits"]
    }
    counts = [0, 0]
    for m, d in shells.items():
        small = m in SHELLS
        vals = list(map(int, list(d.values())[3:7]))
        n, g, passing, ph = vals
        assert (d["mode"] == "full") == small
        assert 0 <= ph <= min(g, passing) <= max(g, passing) <= n <= int(d["trials"])
        b = int(d["b"])
        assert b == (m + 19) // 20
        if small:
            assert vals == [
                int(old[m][field])
                for field in ("eligible", "retained", "heavy", "retained_heavy")
            ]
        else:
            assert n == DRAW
        if m <= 12:
            reference, hh, ff = direct(m)
            assert reference == vals
        for k in [b, 4, 6] if small else [b]:
            counts[0] += k
            counts[1] += m * (k + 1)
            total = [0] * 4
            for h in range(1, k + 1):
                v = runs[m, k, h]
                assert 0 <= v[3] <= min(v[2], v[1]) <= max(v[2], v[1]) <= v[0]
                if not small:
                    assert all(x % 2 == 0 for x in v)
                if m <= 12:
                    assert v == [hh[k, h, i] for i in range(4)]
                total = [x + y for x, y in zip(total, v)]
            if small:
                assert total[:2] == [
                    sum(comb(c, k) * hist[m][c, j] for c in range(m + 1))
                    for j in range(2)
                ]
                if k == b:
                    assert total[:2] == [
                        int(old[m][field]) for field in ("marked_sum", "marked_merged")
                    ]
            for s in range(m):
                prev = total[:2]
                for r in range(k + 1):
                    v = splits[m, k, s, r]
                    if not r:
                        assert v == total[:2]
                    assert all(x <= y for x, y in zip(v, prev))
                    assert (
                        0
                        <= v[1]
                        <= v[0]
                        <= g * (g - int(not small)) * comb(m - r, k - r)
                    )
                    if m <= 12:
                        assert v == [ff[k, s, r, i] for i in range(2)]
                    prev = v
    assert (
        counts
        == [len(runs), len(splits)]
        == [len(files[k]) for k in ("runs", "splits")]
    )
    print(
        f"Verified {counts[0]} run bins, {counts[1]} rotation/split bins and independent full scans at m=10,12."
    )


def reference_probability(m, b):
    # Count fair ordered choices by the last selected position, keeping
    # rational probability mass for interruption of each intervening gap.
    totals = [F(1)] * m
    for _ in range(1, b):
        old, totals = totals, []
        mass = survival = F(0)
        for a in old:
            totals.append(mass - survival)
            mass += a
            survival = a + survival / 4
    return sum(totals) / comb(m, b)


def fair():
    for m, expected in zip(SAMPLES, [933903, 871143, 812351, 757432, 706181, 627026]):
        b = (m + 19) // 20
        k = m - 2 * b + 1
        coefficient = sum(
            F(comb(b - 2 + i, i) * comb(b + k - i, b), 4**i) for i in range(k + 1)
        )
        exact = F(3, 4) ** (b - 1) * coefficient / comb(m, b)
        assert reference_probability(m, b) == exact
        assert round(exact * 10**6) == expected
    print("Verified the independent-letter reference probabilities by gap recursion.")


def wide():
    # Known pairs with matches across the 64-bit boundary and at the last
    # position. Direct subsets test the C++ counter independently of its
    # polynomial and the cyclic order. Draw identities are distinct here.
    m, k = 126, 7
    mask = (1 << m) - 1
    for loc in [
        (0, 1, 7, 9, 62, 63, 64, 65, 69, 71, 125),
        (0, 25, 50, 75, 100, 125, 1, 26, 51, 76, 101, 2),
    ]:
        match = sum(1 << i for i in loc)
        rows = [(0, 0, 10, 1), (mask ^ match, 0, 10, 1)]
        data = list(count(m, True, rows, k))
        hits = Counter()
        freq = Counter()
        pi = order(m) * 2
        for choice in combinations(sorted(loc), k):
            hits[
                1
                + sum(
                    any(i not in loc for i in range(a + 1, b))
                    for a, b in pairwise(choice)
                )
            ] += 2
            for a in range(m):
                freq[a, 0] += 2
                for r in range(1, k + 1):
                    if pi[a + r - 1] not in choice:
                        break
                    freq[a, r] += 2
        for tag, record in data:
            if tag == "runs":
                h = record[2]
                assert list(record[3:]) == [hits[h]] * 4
            else:
                a, r = record[2:4]
                assert list(record[4:]) == [freq[a, r]] * 2
    print("Verified 126-letter sample counts across the word boundary and cyclic wrap.")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--sample", type=Path)
    args = p.parse_args()
    if args.sample:
        wide()
        for key in FILES:
            assert read(args.sample, "scatter_" + key) == [
                d for d in read(DATA, "scatter_" + key) if int(d["m"]) <= 16
            ]
        print("Compiled scan reproduces every row through m=16.")
        return
    certificate()
    fair()
    grid()
    ranks()
    tables()


if __name__ == "__main__":
    main()
