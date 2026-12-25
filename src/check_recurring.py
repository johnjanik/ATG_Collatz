"""Rational bounds and small independent counts for the signed-gap tests."""

import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import prod
from statistics import median

from check_compatible import rates
from check_increments import read
from check_shared import DL, PL, PU, kl
from compatible_middle import constant
from descent_scan import run as scan_descents
from recurring_kernel import OPTIONS
from recurring_scores import K, M, examples, scans
from scattered_bins import groups, paths
from shared_digits import parity

P6 = F(".00010369")
Q6 = F(".00010943")


def certificate():
    rows = list(read("recurring_kernel"))
    assert OPTIONS == [(6, t, 20, 69, 6, 64, 21) for t in (63080, 63150)]
    assert {tuple(row[:7]) for row in rows} == set(OPTIONS)
    for option, rate, eta in zip(
        OPTIONS, [P6, Q6], [1000071871, 1000075848], strict=True
    ):
        values = rates(option, [r for r in rows if r[:7] == option])
        b, v, upper = values[69]
        assert v == F(eta, 10**9) and upper < rate
        print(
            "Tilt, contrast bound, eta, upper log rate",
            option[1],
            float(b),
            float(v),
            float(upper),
        )


def margins():
    top = F(".00012515")
    low = F(".000125")
    target = F(".001")
    loss = 8 * top - target
    assert loss == F(".0000012") and F("7.99") * top < target
    d2 = F(".00000011")
    d9 = F(".00000908")
    assert 2 * kl(PU, F(".6308")) < d2
    assert 9 * kl(PL, F(".6315")) < d9
    cost = F(".0732")
    assert F(".8016") - cost == F(".7284")
    assert F(".8016") - 9 * cost == F(".1428")
    assert F("1.01") * top < F(".00589")
    assert F(".000105") + d2 < (F(".99") - 2 * cost) * low
    assert F(".000123") + d2 < F(".99") * low
    assert F(".000905") + d9 + 9 * cost * top < target
    assert F(".000990") + d9 < target
    raw_goal = target - 9 * cost * top - d9
    assert F(".00090847") < raw_goal == F(".00090847118")
    raw = F(9, 2) * (5 * F(".000105") - (5 * P6 + Q6) / 6)
    assert raw == F(".00189159")
    assert raw + raw_goal > F(".0028")
    # Summing the twenty tests with one block removed pays the sixth
    # moment once, so the coefficient left on the full pair score is 14.
    pair_root = (20 * F(".000105") - P6 - F(".00001")) / (20 - 6)
    restricted = F(".00272137")
    assert F(9, 2) * (5 * pair_root - (5 * P6 + Q6) / 6) > restricted
    raw_exponent = (19 * F(".001095") + 8 * F(".00001") - restricted) / 20
    assert raw_exponent == F(".0009081815") < raw_goal
    floor = (20 * F(".000905") + restricted - 8 * F(".00001")) / 19
    assert F(".00109165") < floor < F(".001095")
    assert restricted + raw_goal > F(".00362984")
    assert (restricted + raw_goal - 8 * F(".00001")) / 19 > F(".000186")
    cutoff = F(".00000130")
    assert loss + d2 / 2 < cutoff
    star = 8 * (5 * F(".000123") - P6 - cutoff)
    assert star == F(".00408008")
    saving = F(".00407958")
    assert star - 9 * d2 / 2 > saving
    pair_mark = (20 * F(".000123") - P6 - F(".0001")) / (20 - 6)
    assert F(".00099916") - 7 * top - d2 == F(".000123")
    assert pair_mark == F(".000161165")
    strong = 8 * (5 * pair_mark - P6 - cutoff)
    assert strong == F(".00560668")
    enhanced = F(".00560618")
    assert strong - 9 * d2 / 2 > enhanced
    counted = (19 * (F(".001296") + d9) + 8 * F(".0001") - enhanced) / 20
    assert counted == F(".000999517") < target
    margin = target + enhanced - 8 * F(".0001") - 19 * F(".000305")
    assert margin == F(".00001118") > 0
    assert target + F(".000305") - top > F(".001179")
    assert 20 * (1 - F(".94995554")) > 1
    assert DL > F(".94995")
    print(
        "Raw threshold, pair restriction, conditional saving",
        float(raw_goal),
        float(raw),
        float(saving),
    )
    print("After block removal, upper exponents", float(raw_exponent), float(counted))


def finite_orders():
    # For each small length, solving the affine cycle equation must match the
    # actual shortcut states and the two possible rotations of 1,2.
    for m in range(1, 15):
        q = 1 << m
        found = set()
        for w in range(q):
            d = 3 ** w.bit_count()
            c = constant(w)
            x = (-c * pow(d, -1, q)) % q
            assert parity(x, m) == w
            if q > d and c > 0 and c % (q - d) == 0:
                start = c // (q - d)
                assert parity(start, m) == w
                y = start
                for _ in range(m):
                    y = (3 * y + 1) // 2 if y % 2 else y // 2
                assert y == start
                found.add(start)
        assert found == ({1, 2} if m % 2 == 0 else set())
    total = 0
    for m, k, h in ((12, 8, 4), (19, 12, 9), (19, 12, 18), (22, 14, 10), (22, 14, 20)):
        Q, D, H = 1 << m, 3**k, 1 << h
        _, _, _, G, R, _ = groups(m, k, h)
        assert D > 2 * G and R <= 4 * H and H <= 4 * R
        bins = Counter()
        rotated = Counter()
        overlap = set()
        for w, c in paths(m, k):
            x = -pow(D, -1, Q) * c % Q
            t = (D * x + c) // Q
            y = pow(Q * H, -1, D) * c % D
            z = y // G
            b = -pow(D, -1, H) * t % H
            assert t < 2 * D and t % D == (H * y) % D
            assert b == ((H * y) // D - int(t >= D)) % H
            bins[z] += 1
            rotated[b] += 1
            overlap.add((z, b))
            total += 1
        for i in [0, 1]:
            assert max(Counter(p[i] for p in overlap).values()) <= 12
        p1, p2 = (sum(v**9 for v in c.values()) for c in (bins, rotated))
        assert p1 <= 12**8 * p2 and p2 <= 12**8 * p1
    print("Cycle equations through length 14, exact terminal comparisons", total)


def filtered_counts():
    # Test two six-bit blocks with actual changes of the second offset
    # at the same signed gap, lift and first-block weight.
    m, k, h = 12, 8, 4
    q0, d = 1 << 6, 3**k
    _, _, _, g, _, _ = groups(m, k, h)
    by_bin = defaultdict(list)
    for w, c in paths(m, k):
        y = pow(1 << (m + h), -1, d) * c % d
        by_bin[y // g, (w % q0).bit_count()].append((y, c, w))

    def differences(row):
        return tuple(x - row[0] for x in row[1:])

    for q, a, b in [(2, 1577, 923), (9, 1263, 737)]:
        den = (a + b) // 2
        f = []
        for x in range(q0):
            ones = parity(x, 6).bit_count()
            f.append(a**ones * b ** (6 - ones))
        counts = Counter()
        for (_, v), group in by_bin.items():
            for items in combinations(sorted(group), q):
                labels, links, words = zip(*items)
                gap, lift = differences(labels), differences(links)
                assert all(
                    ((j << (m + h)) - l) % d == 0
                    for j, l in zip(gap, lift, strict=True)
                )
                state = lift
                history = []
                for i, (weight, rest) in enumerate(((v, k - v), (k - v, 0))):
                    pieces = [(w >> (6 * i)) % q0 for w in words]
                    block_links = [constant(w) for w in pieces]
                    shifts = tuple(
                        -pow(3 ** (weight + rest), -1, q0) * l % q0 for l in state
                    )
                    xs = [-pow(3**weight, -1, q0) * l % q0 for l in block_links]
                    assert shifts == tuple(x % q0 for x in differences(xs))
                    next_state = []
                    for l, change in zip(state, differences(block_links), strict=True):
                        value, r = divmod(l - 3**rest * change, q0)
                        assert not r
                        next_state.append(value)
                    state = next_state
                    history.append(shifts)
                assert not any(state)
                counts[v, gap, lift, tuple(history)] += 1
        masses = Counter()
        weighted = F(0)
        for (v, gap, lift, history), n in counts.items():
            z = prod(
                sum(prod(f[(x + t) % q0] for t in (0, *offsets)) for x in range(q0))
                for offsets in history
            )
            accepted = F(n * (a**k * b ** (m - k)) ** q, z)
            masses[v, gap, lift] += accepted
            weighted += accepted * F(z, (1 << m) * den ** (m * q))
        assert 0 < max(masses.values()) <= 1
        if q == 2:
            assert (len(masses), len(counts), sum(counts.values())) == (85, 90, 169)
            assert counts[5, (334,), (1528,), ((8,), (58,))] == 2
            assert counts[5, (334,), (1528,), ((8,), (59,))] == 2
        else:
            assert sum(counts.values()) == 1
        multiplier = F((1 << m) * den ** (m * q), (a**k * b ** (m - k)) ** q)
        assert weighted * multiplier == sum(counts.values())
        print(
            "Inputs per tuple, accepted tuples, histories",
            q,
            sum(counts.values()),
            len(counts),
        )


def first_drop():
    power, envelope, record = 1, 0, 0
    last = None
    for k in range(1, 15602):
        envelope = 3 * envelope + (1 << (power.bit_length() - 1))
        power *= 3
        t = power.bit_length()
        gap = (1 << t) - power
        if k < 15601:
            assert envelope < (1 << 26) * gap
            if envelope // gap > record:
                record = envelope // gap
                last = k, t
    assert (record, last) == (58068030, (14936, 23673))
    assert (t, envelope // gap) == (24727, 206178386)

    # Compare the multiplicative and actual descents with unbounded integers.
    def first(x):
        y = x
        three = 1
        peak = 0
        drop = None
        for j in range(1, 2049):
            if y % 2:
                three *= 3
                y = 3 * y + 1
            y //= 2
            peak = max(y, peak)
            if three < (1 << j) and drop is None:
                drop = j
            if y < x:
                return j, drop, peak
        raise AssertionError("no descent in scan")

    table = list(read("first_descent"))
    assert len(table) == 25 and sum(row[1] for row in table) == (1 << 26) - 2
    for i, (b, n, miss, candidate, steps, w, diff, peak, u) in enumerate(table, 1):
        assert b == i and n == 1 << b and miss == candidate == diff == 0
        assert first(w)[:2] == (steps, steps)
        assert first(u)[2] == peak
        if b <= 14:
            visits = [first(x) for x in range(n, 2 * n)]
            assert all(j == k for j, k, _ in visits)
            assert (steps, -w) == max(
                (j, -(n + i)) for i, (j, _, _) in enumerate(visits)
            )
            assert (peak, -u) == max(
                (v, -(n + i)) for i, (_, _, v) in enumerate(visits)
            )
    assert max((row[4], -row[5]) for row in table) == (376, -63728127)
    assert max(row[7] for row in table) == 237318849425546
    print("Exact first-drop height envelope through step", t - 1)


def scanner():
    # Independent small test, including repeated, negative and wrapping offsets.
    m, k = 9, 6
    Q = 1 << m
    shifts = [tuple(s * i for i in range(1, 9)) for s in (0, 1, -3, 41, 515)]
    live = {w for w, _ in paths(m, k)}
    for delta, (fixed, admissible, hist) in zip(
        shifts, scans(m, k, shifts), strict=True
    ):
        counts = [0] * (9 * m + 1)
        f = a = 0
        for x in range(Q):
            words = [parity(x + d, m) for d in (0, *delta)]
            counts[sum(w.bit_count() for w in words)] += 1
            f += all(w.bit_count() == k for w in words)
            a += all(w in live for w in words)
        assert (f, a, counts) == (fixed, admissible, hist)


def finite_scores():
    table = list(read("recurring_scores"))
    assert len(table) == 220
    scale = 1263 ** (9 * K) * 737 ** (9 * (M - K))
    den = (1 << M) * 1000 ** (9 * M)
    for (mask, raw, fixed, *rest), (source, shifts, counts) in zip(
        table, examples(), strict=True
    ):
        assert source == mask and len(shifts) == 8 and counts == rest[:-1]
        assert fixed >= counts[0] and counts[1] == counts[2] and counts[3:] == [3, 3]
        assert raw * den * 10**6 < (rest[-1] + 1) * 10**12 * 3 * scale
        assert (raw + 1) * den * 10**6 > rest[-1] * 10**12 * 3 * scale
    assert [sum(row[i] for row in table) for i in range(2, 8)] == [
        1379,
        935,
        935,
        935,
        660,
        660,
    ]
    data = [row[-1] for row in table]
    assert (min(data), median(data), max(data)) == (
        2256272189208,
        3450732920317.5,
        7007081834944,
    )
    print(
        "Repeated patterns, binary starts checked in full regeneration",
        len(data),
        len(data) * (1 << M),
    )


if __name__ == "__main__":
    certificate()
    margins()
    finite_orders()
    filtered_counts()
    first_drop()
    finite_scores()
    if "--binaries" in sys.argv:
        scanner()
        assert scan_descents() == list(read("first_descent"))
        short = scan_descents(6, 1)
        assert all(
            row[2] == row[1] // 2 and row[3] == (1 << row[0]) + 1 for row in short
        )
