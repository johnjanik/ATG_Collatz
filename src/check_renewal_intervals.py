"""Outward bounds, local decoding and independent tests of synchronized cuts."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from math import comb, factorial, isqrt, perm

from check_increments import read
from check_shared import DL, PL, PU, entropy, logs
from compatible_middle import constant
from renewal_core import local_vectors, peel, terminal_interval
from renewal_intervals import masks
from scattered_bins import groups
from translation_stats import CASES, code, matches


def root_upper(x, steps):
    scale = 1 << 192
    for _ in range(steps):
        x = F(1 + isqrt(int(x * scale**2)), scale)
    return x


def moment(steps):
    # Raise an upper bound for pi(b) to the positive power 1 - 2^-steps.
    # For b >= 129 the successive powered term ratio is below 1/2.
    r = F(129, 126) * (1 - PL)
    order = 1 << steps
    assert r ** (order - 1) < F(1, 2) ** order
    total = 0
    for b in range(4, 130):
        p = comb(b - 1, 3) * PU**4 * (1 - PL) ** (b - 4)
        term = p * root_upper(1 / p, steps)
        total += term * (2 if b == 129 else 1)
    return total


def volumes():
    # Bounds for two positive moments. The tail starts at 129 and
    # subsequent terms decrease by at least a factor two.
    ratio = F(129, 126) * (1 - PL)
    assert ratio**64 * F(129, 126) < F(1, 2) ** 64
    sparse = window = F(0)
    for b in range(4, 130):
        size = comb(b - 1, 3)
        wt = (2 if b == 129 else 1) * size * PU**4 * (1 - PL) ** (b - 4)
        sparse += wt * root_upper(1 + F(size - 1, 256), 6)
        # 2^(-.510*b), rounded upwards without a floating point power.
        # Use the smallest dyadic a/2^192 with a^100 >= 2^(19200-51b).
        lo, hi = 0, 1 << 192
        target = 1 << (19200 - 51 * b)
        while hi - lo > 1:
            mid = (hi + lo) // 2
            if mid**100 >= target:
                hi = mid
            else:
                lo = mid
        window += wt * root_upper(F(size * hi, 1 << 192), 6)
        if 5 <= b <= 16:
            assert logs(1 + F(size - 1, 1024))[1] < F(".04412") * (b - 4)
    assert window < 1 and sparse < F("1.001144")
    u = F(".00000121")
    assert 64 * (PU / 4 * logs(F("1.001144"))[1] + u) < F(".01674")
    assert 10 * F(".00828") + F(".04412") * (1 - PL) + F(2, 3) * F(".002") < F(".10059")
    assert F(2, 3) * F(".1508") < F(".10059")
    for length, scattered in [(".197", "0"), ("0", ".01047"), (".12", ".0028")]:
        bound = F(".510") * F(length) + 64 * u if F(length) else 0
        if F(scattered):
            bound += F(".01674") + 8 * F(scattered)
        assert bound < F(".10059")
    assert F(".510") * F(".154") + 64 * u < F(".07862")
    assert F(".01674") + 8 * F(".00773") < F(".07862")
    assert F(".510") * (1 - DL + F(".00052")) + 64 * u < F(".025866")
    print("Window and scattered-change volumes passed.")


def constants():
    s256, s64 = map(F, ("1.007605021", "1.030818616"))
    assert moment(8) < s256 and moment(6) < s64
    e, cap = F(".00052"), F(".00012515")
    budget = 8 * cap - F(".001")
    cost = F(".00000121")
    assert budget < cost
    assert F(".4417") / 256 - PU / 4 * logs(s256)[1] > F(".00000133") > cost
    assert 64 * (PU / 4 * logs(s64)[1] + 9 * cost) < F(".4428")
    log_e = logs(sum(F(1, factorial(n)) for n in range(12)))[0]
    assert 8 * PL**2 * e**2 * log_e > F(".000001242") > cost
    assert F(".00012311") + 7 * cap < F(".001")
    for b in range(4, 13):
        assert comb(b - 1, 3) ** 3 <= 2 ** (2 * b)
    assert F(12, 9) ** 3 < 4
    threshold = 9 * DL - 8 + F(".001")
    assert threshold > F(".550599")
    assert F(".45") + 8 * e + F(".0964") < threshold
    assert F(".45") + 9 * e + F(".0959") < threshold
    assert 9 * e == F(".00468")
    assert 8 * e == F(".00416")
    for records, copies in [(".4417", ".1047"), (".4428", ".1036")]:
        assert 8 * e + F(records) + F(copies) == F(".55056") < threshold
    assert 8 * e + F(".4417") + F(".025866") + F(".0788") < threshold
    # Greedy grouping and simultaneous deletion of small outside classes.
    window = F(".0000026")
    assert 30000 * window < F(".0788")
    assert 10000 * F(".0001") == 1
    assert window - budget == F(".0000014")
    assert 1 - F(".0001") - e == F(".99938")
    # Renewal energy for a fixed-end cell, using the argument of [1].
    loss = F(".001")
    assert F(".002") + 60 * loss + entropy(loss, 0) < F(".075")
    assert 10 * F(".000070") < F(".72") * loss
    assert F(".0788") - F(".000070") > F(".075")
    print("Renewal, masking, history, fixed-end and energy rates passed.")


def check_core():
    # A single local block with weight four and prescribed first boundary.
    # Local slots may coincide. Test all nonempty subsets of small tables.
    B = 7
    links = {w: constant(w) for w in range(1 << B) if w.bit_count() == 4}
    labels = {w: code(w, B, 4) for w in links}
    mass = Counter(labels.values())
    strict = 0
    tested = 0
    for modulus in (None, 1 << B):
        for a, b in [
            (1, 2),
            (2, 4),
            (3, 6),
            (5, 12),
            (7, 10),
            (1, 3),
            (4, 8),
            (6, 12),
            (1, 5),
            (2, 3),
        ]:
            V = local_vectors(links, (a, b) * 4, modulus)
            assert 0 <= len(V) <= 13
            for rel in (False, True):

                def denom(r, rel=rel):
                    return mass[r] if rel else 1

                def degree(S, v):
                    return min(
                        F(sum(labels[u[j]] == labels[w] for u in S), denom(labels[w]))
                        for j, w in enumerate(v)
                    )

                opt = {v: 0 for v in V}
                for size in range(1, len(V) + 1):
                    for S in combinations(V, size):
                        score = min(degree(S, u) for u in S)
                        for v in S:
                            opt[v] = max(opt[v], score)
                order = list(peel(V, labels, rel))
                assert len(order) == len(V)
                for v, j, r, rank, value in order:
                    assert value == opt[v] and F(rank, denom(r)) <= value
                    bucket = [u for u, *_ in reversed(order) if labels[u[j]] == r]
                    assert bucket[rank - 1] == v
                    strict += value < degree(V, v)
                    tested += 1
    assert tested and strict
    print(
        "Local rank and exhaustive subset checks passed.",
        tested,
        "values,",
        strict,
        "strict improvements.",
    )


def rectangle():
    *_, G, R, classes = groups(20, 13, 7)
    rows = [
        (445915, 433623),
        (678875, 240599),
        (437947, 409271),
        (433083, 322487),
        (445819, 433527),
        (678779, 240503),
        (706427, 694135),
        (369659, 340983),
        (666619, 564215),
    ]
    assert (G, R) == (19683, 81)
    labels = classes[1, 0]
    for column, (z, change) in enumerate(
        [(0, 0), (12, -236196), (56, -331776), (68, -567972)]
    ):
        words = [(row[column % 2] & 31) | (row[column // 2] & ~31) for row in rows]
        assert len(set(words)) == 9
        assert code(words[0], 20, 4) == (5, 6, 7, 1, 1)
        for (a, _), w in zip(rows, words):
            assert (w & 31).bit_count() == 4 and labels[w] // G == z
            assert constant(w) - constant(a) == change
    print("All 36 links of the two-interval example passed.")
    products([x for x, _ in rows])


def products(words):
    # Same history with the cap and original profile removed. Keep the
    # weight at t=5 and survival, then enumerate both complete local tables.
    D, G, inv = 3**13, 3**9, pow(2**27, -1, 3**13)

    def differences(v):
        return tuple(constant(w) - constant(v[0]) for w in v[1:])

    lift = differences(words)
    lo, hi = terminal_interval(lift, inv, D, G)
    assert (lo, hi) == (6993, 14769)

    def local(n, k, start, weight):
        return {
            x: constant(x)
            for x in range(1 << n)
            if x.bit_count() == k
            and all(
                3 ** (weight + (x % (1 << i)).bit_count()) >= 1 << (start + i)
                for i in range(1, n + 1)
            )
        }

    left = local_vectors(local(5, 4, 0, 0), differences([x % 32 for x in words]))
    right = local_vectors(local(15, 9, 5, 4), differences([x // 32 for x in words]))
    assert len(left) == 3 and len(right) == 2

    # Refine the record as in the paper. At both cuts the preceding
    # endpoint lies outside, so pin the first four one positions.
    def record(x, n):
        return tuple(i for i in range(n) if (x >> i) & 1)[:4], code(x, n, 4)

    A = Counter(record(v[0], 5) for v in left)
    Z = Counter(
        record(v[0], 15) for v in right if lo <= 32 * inv * constant(v[0]) % G <= hi
    )
    counts = Counter()
    for a, b in product(left, right):
        row = tuple(u + 32 * v for u, v in zip(a, b))
        assert differences(row) == lift
        if len({(inv * constant(w) % D) // G for w in row}) == 1:
            counts[record(a[0], 5), record(b[0], 15)] += 1
    assert sum(counts.values()) == 6
    for l in (1, 2):
        assert sum(x**l for x in counts.values()) == sum(
            x**l for x in A.values()
        ) * sum(x**l for x in Z.values())
    # Check the terminal interval independently on all labels, including
    # wraparound, empty ranges and difference vectors too large to fit.
    D, G, A = 81, 9, 32
    inv = pow(A, -1, D)
    accepted = rejected = 0
    for a, b, c in combinations(range(1, D), 3):
        lift = (A * a, A * b, A * c)
        interval = terminal_interval(lift, inv, D, G)
        for y in range(D):
            match = all((y + j) % D // G == y // G for j in (a, b, c))
            assert match == (
                interval is not None and interval[0] <= y % G <= interval[1]
            )
            accepted += match
            rejected += not match
    assert accepted and rejected
    print(
        "Exact local products and",
        accepted + rejected,
        "terminal quotient checks passed.",
    )


def scans():
    table = list(read("renewal_intervals"))
    assert [r[:3] + (r[5],) for r in table] == [
        (*args, i) for args in CASES for i in masks(args[1])
    ]
    for m, k, h, G, R, mask, base, aligned, equal, one, several in table:
        assert base >= aligned >= equal == one + several >= 0
        assert all(
            n % (2 * factorial(8)) == 0 for n in (base, aligned, equal, one, several)
        )
    # Independent count from the previous scanner, using only the anchor slot.
    m, k, h = CASES[0]
    *_, g, _, classes = groups(m, k, h)
    base = sum(2 * b * perm(r - 1, 8) for *_, r, a, b in matches(m, k, h, classes, g))
    # Enumerate eligible sets of eight, instead of grouping prefix signatures.
    expected = {mask: [0] * 4 for mask in masks(k)}
    for words in classes.values():
        bins = defaultdict(list)
        for w, y in words.items():
            bins[y // g].append(w)
        for left, right in combinations(bins.values(), 2):
            if min(len(left), len(right)) < 9:
                continue
            by_shift = defaultdict(list)
            for a, b in product(left, right):
                by_shift[constant(b) - constant(a)].append((a, b))
            for pairs in by_shift.values():
                if len(pairs) < 9:
                    continue
                for a, b in pairs:

                    def ends(w):
                        return [j + 1 for j in range(m) if w >> j & 1][3::4]

                    if ends(a) != ends(b):
                        continue
                    for mask, out in expected.items():
                        cuts = [
                            (j + 1, t)
                            for j, t in enumerate(ends(a)[:-1])
                            if mask >> j & 1
                        ]

                        def ok(w, cuts=cuts):
                            return all(
                                (w % (1 << t)).bit_count() == 4 * j for j, t in cuts
                            )

                        others = [
                            (u, v) for u, v in pairs if u != a and ok(u) and ok(v)
                        ]
                        for eight in combinations(others, 8):
                            inc = 2 * factorial(8)
                            out[0] += inc
                            starts = [0] + [t for _, t in cuts] + [m]
                            changed = 0
                            for lo, hi in pairwise(starts):

                                def piece(w, hi=hi, lo=lo):
                                    return constant((w % (1 << hi)) >> lo)

                                jumps = {
                                    piece(v) - piece(u) for u, v in (*eight, (a, b))
                                }
                                if len(jumps) != 1:
                                    break
                                changed += jumps != {0}
                            else:
                                out[1] += inc
                                out[2 if changed == 1 else 3] += inc
    for row in table:
        if row[:3] == CASES[0]:
            assert list(row[6:]) == [base, *expected[row[5]]]
    print("Table identities and independent length-19 scan passed.")


if __name__ == "__main__":
    volumes()
    constants()
    check_core()
    rectangle()
    scans()
