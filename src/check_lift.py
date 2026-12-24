"""Exact checks for the paper on the mixed dyadic and ternary correlations."""

import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial
from pathlib import Path

from check_collatz import step
from check_overlap import log2_interval
from lifted_profile import HEADER, moments, ranks

DATA = Path(__file__).resolve().parents[1] / "data"


def constants():
    """The bounds for M and J are checked separately by check_cancellation."""

    def lo(x):
        return log2_interval(F(x))[0]

    def hi(x):
        return log2_interval(F(x))[1]

    pl, ph = 1 / hi(3), 1 / lo(3)
    assert F(".63092975") < pl < ph < F(".63092976")

    def entropy_lower(q):
        return -q * hi(q) - (1 - q) * hi(1 - q)

    def entropy_upper(q):
        return -q * lo(q) - (1 - q) * lo(1 - q)

    # H is decreasing on [1/2,1].
    dl, dh = entropy_lower(F(".63092976")), entropy_upper(F(".63092975"))
    assert F(".9499555") < dl < dh < F(".9499556")
    assert entropy_upper(F(".62585950")) < F(".9538")
    assert 1 - F(".09232") - (1 - F(".9538")) / 32 < F(".906244")
    assert 2 * dh - 1 < F(".9")
    e = F("1.6447")
    assert 1 + hi(e) - lo(1 + e) < F(".314721")
    a, a0, lam = F("3.037"), F("1.9"), F(".705")
    assert lam * lo((1 + a) / (1 + a0)) - (1 - lam) > F(".0414")
    assert lam * hi(a / a0) - (1 - lam) * lo(3) < F(".0095")
    assert F(".9002341") + F(".02") * F(".1326308") + F(".01") * F(".314721") < F(
        ".906034"
    )
    assert F(".24888") < (dl - F(30, 32)) / (1 - dl)
    assert 32 * (dl - (1 - dl) * F(".03")) - 30 > F(".3505")
    assert 32 * (dl - (1 - dl) * F(".24")) - 30 > F(".0142")
    print("Excursion, cell average and comparison exponents passed rational checks.")


def middle_words():
    """Inspect every middle word of length <=13, including nonsurviving pieces."""
    collisions = 0
    for length in range(1, 14):
        fibres = Counter()
        samples = set()
        for bits in product(range(2), repeat=length):
            odd = val = 0
            fall = F(1)
            for j, bit in enumerate(bits):
                if bit:
                    val = 3 * val + (1 << j)
                    odd += 1
                fall = max(fall, F(1 << (j + 1), 3**odd))
            assert F(val, 3**odd) <= length * fall / 3
            assert (odd, val) not in samples
            samples.add((odd, val))
            fibres[odd, val % 3**odd, fall] += 1
        for (_, _, fall), number in fibres.items():
            assert number <= (length + 1) * fall
            collisions += number - 1
    assert collisions > 0
    print("The middle-word test encountered collisions and verified the lift bound.")


def table():
    with (DATA / "signed_profile.csv").open() as f:
        raw = {(int(r["m"]), int(r["j"])): r for r in csv.DictReader(f)}
    with (DATA / "lifted_profile.csv").open() as f:
        reader = csv.reader(f)
        assert next(reader) == HEADER
        rows = [tuple(map(int, r)) for r in reader]
    assert [row[:4] for row in rows] == [
        (m, k, j, i)
        for m, k in ((10, 7), (19, 12))
        for j in range(m)
        for i in range(k + 2)
    ]
    normalized = {}
    for m, k, j, i, x, y, den, u, a, b, v, c, d in rows:
        ref = raw[m, j]
        assert den == 3**i << (m - j)
        assert (x, y) == {10: (30, 226), 19: (2652, 14990)}[m]
        # Every progression leaves at most one term per prefix unpaired.
        assert u <= int(ref["unsigned_sum"])
        for mx, sq, pow32 in ((u, a, b), (v, c, d)):
            assert 0 <= mx**2 <= sq <= mx**2 << j
            assert sq**16 <= pow32 << (15 * j)
            assert pow32 <= sq * mx**30
        if not i:
            assert u == max(abs(int(ref["min_delta"])), abs(int(ref["max_delta"])))
            assert (a, b) == (int(ref["sum_2"]), int(ref["sum_32"]))
            assert v == c == d == 0
        # Exactly the Cauchy interval for the unknown inner product.
        raw_sq = int(ref["sum_2"]) * 3 ** (2 * i)
        assert (raw_sq - a - c) ** 2 <= 4 * a * c
        normalized[m, j, i] = tuple(
            F(z << (31 * j), (x * y * 3**i) ** 32) for z in (b, d)
        )
    assert max((normalized[19, j, 0][0], j) for j in range(19))[1] == 15
    for j, i, p, r in [
        (15, 0, ".091389", "0"),
        (15, 1, ".049339", ".080736"),
        (15, 9, ".001209", ".091269"),
        (17, 0, ".089176", "0"),
        (17, 11, ".000916", ".089424"),
    ]:
        for actual, ref in zip(normalized[19, j, i], (p, r)):
            eps = F(1, 2000000)
            assert max(0, F(ref) - eps) ** 32 <= actual < (F(ref) + eps) ** 32
    print("All 356 scale pairs, the signed comparison and the rounded norms passed.")


def small_lift(m, k):
    """Build actual endpoint representatives and second residues directly."""
    actual = {}
    y = set()
    for a in range(1 << m):
        z = a
        w = 0
        first = second = True
        for j in range(1, m + 1):
            w += z & 1
            z = step(z)
            first &= 3**w >= 1 << j
            second &= 3 ** (k + w) >= 1 << (m + j)
        if first and w == k:
            actual.setdefault(z % (1 << m), z)
        if second:
            y.add(a)
    return actual, y


def check_small(binaries):
    for m, k in ((3, 2), (4, 3), (5, 4), (6, 4), (7, 5), (8, 6), (10, 7)):
        x, y = small_lift(m, k)
        q = 1 << m
        ref = list(ranks(m, k)) if binaries else None
        mu = Counter(x.values())
        for i in range(k + 2):
            period = 3 ** (k + 1 - i)
            if i:
                # Use the previous finer count, adding the three children.
                old = mu
                mu = Counter()
                for t in range(3 ** (k + 1)):
                    mu[t] = sum(
                        old[(t + l * period) % (3 ** (k + 1))] for l in range(3)
                    )
            vector = [0] * q
            for t, count in mu.items():
                if not count:
                    continue
                for b in y:
                    vector[(b - t) % q] += count
            assert sum(vector) == 3**i * len(x) * len(y)
            if ref:
                assert ref[i] == (i, len(x), len(y), vector)
            for j in range(m):
                n = 1 << j
                folded = [sum(vector[a :: 2 * n]) for a in range(2 * n)]
                diff = [folded[a] - folded[a + n] for a in range(n)]
                # Directly form the absolute kernel bound even at the last bit.
                hist = Counter(b % (2 * n) for b in y)
                gross = sum(abs(hist[a] - hist[a + n]) for a in range(n))
                assert max(map(abs, diff)) <= len(x) * gross
                if m == 10:
                    with (DATA / "lifted_profile.csv").open() as f:
                        row = next(
                            r
                            for r in csv.DictReader(f)
                            if (int(r["m"]), int(r["j"]), int(r["i"])) == (m, j, i)
                        )
                    assert moments(diff) == tuple(int(row[k]) for k in HEADER[7:10])
    print(
        "Direct ternary averaging and dyadic cancellation checked on seven cases."
        + (" All rank vectors matched the transform." if binaries else "")
    )


def cell_test():
    """Compare the two cell constructions with exhaustive permutations of tiny sets."""
    q = 16
    for h, l in ((1, 1), (2, 0), (0, 2)):
        x, y = small_lift(4, 3)
        b = (1 << h) * 3**l
        cells = [set(range(a, q, b)) for a in range(b)]
        choices = [list(combinations(cell, len(cell & x.keys()))) for cell in cells]
        # Every listed subset is equally likely for a uniform within-cell permutation.
        systems = [set().union(*blocks) for blocks in product(*choices)]
        for s in range(q):
            target = {(a - s) % q for a in y}
            mean = sum(F(len(c & x.keys()) * len(c & target), len(c)) for c in cells)
            best = sum(min(len(c & x.keys()), len(c & target)) for c in cells)
            counts = [len(v & target) for v in systems]
            assert mean == F(sum(counts), len(counts)) and best == max(counts)
            for t in range(1, len(x) + 1):
                moment = F(factorial(t) * sum(comb(n, t) for n in counts), len(counts))
                assert moment <= mean**t
            for v in systems:
                assert Counter(a % (1 << h) for a in v) == Counter(
                    a % (1 << h) for a in x
                )
    print("Cell alignment, random means and retained low bits passed a finite test.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binaries", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O.")
    constants()
    middle_words()
    table()
    check_small(args.binaries)
    cell_test()
