"""Independent checks for simultaneous lift constraints and shift moments."""

import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from math import comb, isqrt, prod
from random import Random

from carry_pressure import SCALE, schedule, weights
from check_increments import read
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs
from check_sieve import viable
from lift_cycles import LENGTHS, closed, minimum_weight, problem
from shared_digits import fibers, parity, words
from shift_shells import DEPTH, PARAMS, correlations, denominator, increments

GROWTH = {9: F("1.00979076"), 16: F("1.02040924")}
RATE = {9: F(".014057"), 16: F(".029148")}


def verify_numerators():
    assert DEPTH == 25 and SCALE == 2**17
    for prime, root in ((2013265921, 31), (3221225473, 5)):
        assert all(prime % i for i in range(2, isqrt(prime) + 1))
        assert (prime - 1) % 2**DEPTH == 0
        assert pow(root, (prime - 1) // 2, prime) == prime - 1
    rows = list(read("shift_shells"))
    assert len(rows) == 2 * DEPTH
    for q, tilt in PARAMS.items():
        entries = [r for r in rows if r[1] == q]
        assert [r[4] for r in entries] == list(range(DEPTH))
        for b, _, a, d, i, n, upper in entries:
            assert F(a, d) == tilt and b == DEPTH and upper >= 0
            assert n == 1 << max(0, b - i - 2)
        z = F(sum(r[-1] for r in entries), denominator(DEPTH, q))
        assert z < {16: F(".03314454"), 9: F(".01237000")}[q]
        assert z < (GROWTH[q] - 1) * GROWTH[q] ** (DEPTH - 1)
        assert logs(GROWTH[q])[1] < RATE[q]
        w = weights(b, tilt)
        assert max(w) < 2013265921
        assert sum(comb(b, i) * x**2 for i, x in enumerate(w)) < 2013265921 * 3221225473
    print("Both depth-25 shell totals, transform primes and recurrence rates passed.")


def check_rates():
    q, tilt = 16, PARAMS[16]
    assert F(".5") < tilt < PL
    x = SIG * logs(3)[1] - 1
    rank = 1 + q * (2 * DU - 1) + RATE[q] + 2 * q * kl(PU, tilt) + (q - 1) * x / 2
    assert rank < F("15.58509")
    u = F(".933592")
    group = 95 * u + 4 * DU / 3
    mixed = (group + 4 * F("15.58509")) / 5
    assert mixed < F("30.459642") and 3 * mixed / 2 < F("45.68947")
    # The diagonal and mean give piecewise linear-fractional bounds.
    # Use the lower endpoint d throughout, then check the break and ends.
    for t in (1, 1 / (1 - DL), 32):
        a = (32 - t) / (96 - t)
        floor = a * (F(1, 3) + 32 * (4 * DL - 1))
        floor += (1 - a) * max(t * DL, 1 + t * (2 * DL - 1))
        assert floor * 3 / 2 > F("45.2971")
    print("Rank moment < 15.58509, price < 45.68947 and diagonal floor > 45.2971.")

    gains = []
    archive = list(read("carry_pressure"))
    for i, l, tau, b in schedule():
        assert i == len(gains)
        if i == 0:
            assert tau == PARAMS[9] and l == 2
            upper = RATE[9]
        else:
            j, num, den = archive[i + 1]
            assert j == i
            upper = logs(F(num, den))[1] / b
        kap = 1 + logs(1 - tau)[0] + PL * logs(tau / (1 - tau))[0]
        gains.append(9 * kap - upper / l - (1 - DL))
    a, b, c = sum(gains[:15]), sum(gains[15:19]) / 4, gains[19]
    assert a > F("1.76731") and b > F(".020934") and c > F(".01469")
    assert 8 - a - F(".23") * b - F(".87") * c + F(".14245") * F(".13") < F("6.2337")
    critical = 8 - a - (DL / (1 - DL) - 15) * b - c
    assert critical < F("6.1347")
    assert 1 + (F("6.1347") - 1) * (1 - DL) < F("1.25697")
    print("Uniform moment coefficient < 6.2337 J. Critical T9 rate < 1.25697.")


def density(b, t):
    return [
        (2 * t) ** w * (2 - 2 * t) ** (b - w)
        for w in (parity(x, b).bit_count() for x in range(1 << b))
    ]


def mixed(f, u, v, shift):
    n = len(f)
    return [
        sum(f[x * u % n] * f[(x + y + shift) * v % n] for x in range(n)) / n
        for y in range(n)
    ]


def new_part(cols):
    n = len(cols[0])
    return (
        sum(
            prod(f[j] for f in cols)
            + prod(f[j + n // 2] for f in cols)
            - 2 * prod((f[j] + f[j + n // 2]) / 2 for f in cols)
            for j in range(n // 2)
        )
        / n
    )


def check_mixed(binaries):
    rng = Random(2121)
    for q, t in PARAMS.items():
        for b in range(2, 6):
            n = 1 << b
            f = density(b, t)
            w = weights(b, t)
            g = [w[parity(x, b).bit_count()] for x in range(n)]
            c = [
                sum(g[i] * g[(i + j) % n] for i in range(n)) for j in range(1 + n // 2)
            ]
            if binaries:
                assert list(correlations(b, t)) == c
            rows = list(increments(c, b, q))
            upper = F(sum(row[2] for row in rows), denominator(b, q))
            C = mixed(f, 1, 1, 0)
            assert 0 <= new_part([C] * q) <= upper
            for _ in range(5):
                cols = [
                    mixed(
                        f,
                        rng.randrange(1, n, 2),
                        rng.randrange(1, n, 2),
                        rng.randrange(n),
                    )
                    for _ in range(q)
                ]
                assert abs(new_part(cols)) <= upper
            low = mixed(density(2, t), 1, 1, 0)
            full = mixed(density(b + 2, t), 1, 1, 0)
            assert new_part([full] * q) <= upper * sum(x**q for x in low) / len(low)
    print("Mixed translated columns, primitive increments and the recurrence passed.")


def check_rank_moments():
    def pairs(xs, n):
        return Counter((x - y) % n for x in xs for y in xs)

    for m, k in ((5, 4), (7, 5), (9, 6), (12, 8)):
        n, d = 1 << m, 3**k
        reps = words(m, k)
        x = [a for a, _ in reps]
        z = [((a * d + c) // n) % n for a, c in reps]
        y = [
            a
            for a in range(n)
            if all(
                3 ** (k + parity(a, j).bit_count()) >= n << j for j in range(1, m + 1)
            )
        ]
        ranks = Counter((b - a) % n for a in z for b in y)
        cx, cz, cy = (pairs(xx, n) for xx in (x, z, y))
        links = Counter(
            ((a - b) % n, (s - t) % n) for a, s in zip(x, z) for b, t in zip(x, z)
        )
        multiplicity = max(Counter(t for _, t in links).values())
        for q in (2, 5, 16):

            def moment(v, q=q):
                return sum(e**q for e in v.values())

            assert moment(ranks) ** 2 <= moment(cz) * moment(cy)
            assert moment(cz) <= multiplicity ** (q - 1) * moment(cx)
    print("Row/column correlation and input-to-endpoint inequalities passed.")


def floor_sum(n, m, a, b):
    """Sum floor((a*i+b)/m) for i from zero to n-1."""
    value = 0
    while True:
        u, a = divmod(a, m)
        v, b = divmod(b, m)
        value += u * n * (n - 1) // 2 + v * n
        n, b = divmod(a * n + b, m)
        if not n:
            return value
        m, a = a, m


def check_partitions():
    """Enumerate all 21,147 partitions using first-appearance labels."""

    def partitions(labels):
        if len(labels) == 9:
            yield labels
            return
        for v in range(max(labels) + 2):
            yield from partitions((*labels, v))

    profiles = Counter()
    for a in partitions((0,)):
        tree = sum(x != y for x, y in pairwise(a))
        cycle = tree + (a[0] != a[-1])
        profiles[max(a), tree, cycle] += 1
    assert sum(profiles.values()) == 21147
    for j in (0, 13, 90):
        for w in range(101):
            assert max(j * r - w * c for r, _, c in profiles) == max(8 * j - 9 * w, 0)
            assert max(j * r - w * t for r, t, _ in profiles) == 8 * max(j - w, 0)
    print("All nine-vertex partitions passed for the cycle and tree.")


def check_local_conditions():
    # At each bit, from fixed lower inputs and difference, the two
    # fresh bits must give the four ordered parity pairs exactly once.
    for s in range(6):
        for x, delta in product(range(1 << s), repeat=2):
            pairs = set()
            for a, b in product(range(2), repeat=2):
                y = x + (a << s)
                z = y + delta + (b << s)
                pairs.add((parity(y, s + 1) >> s, parity(z, s + 1) >> s))
            assert len(pairs) == 4

    for p in (PL, PU):
        pair = (F(3, 4) - p, F(1, 4), F(1, 4), p - F(1, 4))
        assert sum(pair) == 1 and sum(pair[2:]) == pair[1] + pair[3] == p
        assert F(".3") < pair[1] / (1 - p) < F(".7")
        assert F(".3") < pair[3] / p < F(".7")
    assert entropy(F(".3"), 1) > F(".8")
    assert logs(2 - PU)[0] > F(".4")
    assert 72 * PL * (1 - PL) + F(1, 2) < F("17.98")
    assert 4 * (1 - DU) > F(".2001") and (1 - DU) / 20 > F(".002")
    assert 4 * (1 - DL) / 9 < F(".023")
    print("Fresh pair bits and the entropy and disagreement margins passed.")


def check_cycles():
    rows = list(read("lift_cycles"))
    assert [r[0] for r in rows] == list(LENGTHS)
    for m, k, h, j, *r in rows:
        assert (k, h, j) == problem(m)
        sizes, tree, cycle = r[:-2], r[-2], r[-1]
        assert tree == prod(sizes[:8]) and 1 <= cycle <= tree
        sets = []
        for i, size in enumerate(sizes):
            start = i * m // 9
            w = minimum_weight(start)
            end = (3**w - 1).bit_length() + 8 * j * (i + 1) // 9 - 8 * j * i // 9
            A, M, D = 1 << (m + h), (1 << end) * 3 ** (k - w), 3**k
            bound = (1 << j) - 1
            num = floor_sum(bound, M, A, A + D) - floor_sum(bound, M, A, A - D - 1)
            assert 2 * num + 1 == size
            if m <= 240:
                sets.append(
                    [x for x in range(-bound, bound + 1) if (A * x + D) % M <= 2 * D]
                )
        if sets:
            counts = Counter({0: 1})
            for steps in sets:
                fresh = Counter()
                for a, number in counts.items():
                    for b in steps:
                        fresh[a + b] += number
                counts = fresh
            assert counts[0] == cycle == closed(sets)
    assert rows[-1][-2:] == (4289924925, 1555)
    assert closed([[0, -2, 2], [0, 1, -1], [-1, 1]]) == sum(
        sum(t) == 0 for t in product([0, -2, 2], [0, 1, -1], [-1, 1])
    )
    print(
        "Nine-cycle edge sizes passed independent floor sums. Closure replayed through 240."
    )


def check_coverage():
    """Use one common partner per edge for both binary tests and the trit."""
    m, k, h = 12, 8, 10
    q, D, H = 1 << m, 3**k, 1 << h
    A = q * H
    V = (D + k * D // (3 * q)) // H
    nodes = []
    for x, c in words(m, k):
        state = []
        t, W = x, 0
        for s in range(m + 1):
            state.append((W, t))
            W += t % 2
            t = (3 * t + 1) // 2 if t % 2 else t // 2
        for v in range(-V, V + 1):
            nodes.append((v, c - A * v % D, state))

    def near(y, M):
        return abs((y + M // 2) % M - M // 2)

    def ok(i, j, l, r):
        v, f, vs = nodes[i]
        u, e, us = nodes[j]
        s = l
        while 3 ** max(vs[s][0], us[s][0]) > 1 << l:
            s -= 1
        (a, x), (b, y) = vs[s], us[s]
        W = max(a, b)
        L = (3**W - 1).bit_length()
        assert l - 1 <= L <= l
        g = L - s
        B = 3 ** (k - W) << L
        digit = (3 ** (W - a) * x - 3 ** (W - b) * y) >> g
        err = near(A * (v - u) - B * digit, B << (r - L))
        hit = 3 * err <= (9 + W) * D
        if f == e:
            assert hit
        if hit:
            # 3^-(k-W) (U_i-U_j) is close to 0 modulo 2^r
            a = (f - e) * pow(3 ** (k - W), -1, 1 << r)
            assert 3 * near(a, 1 << r) <= (18 + 2 * W) * 3**W
        return hit

    counts = Counter(node[1] for node in nodes)
    exact = sum(n**9 for n in counts.values())
    masks = []
    for i, (_, f, _) in enumerate(nodes):
        mask = [0] * 3
        for j, (_, e, _) in enumerate(nodes):
            if f % 3 != e % 3:
                continue
            a, b = ok(i, j, 0, 6), ok(i, j, 6, 12)
            mask[0] += a
            mask[1] += b
            mask[2] += a and b
        assert mask[-1] >= counts[f]
        masks.append(mask)
    assert (len(nodes), exact) == (1105, 13855)
    totals = [sum(x**8 for x in vals) for vals in zip(*masks, strict=True)]
    assert totals == [161605354878326921, 132278912763192, 156492842]
    print("Both window tests and the same-partner count passed on 1105 candidates.")


def check_profile_product():
    """Compare (18) to scanning full words. Every tree is a star at slot 1."""
    m, k, h = 14, 9, 13
    A, D = 1 << (m + h), 3**k
    V = (D + k * D // (3 << m)) >> h
    lifts = range(-V, V + 1)
    cuts = [(0, 0), (4, 3), (8, 6), (14, 9)]

    def local_inputs(s, W, end, f):
        b = end - s
        for x in range(1 << b):
            if parity(x, b).bit_count() != f - W:
                continue
            if all(
                3 ** (W + parity(x, j).bit_count()) >= 1 << (s + j)
                for j in range(1, b + 1)
            ):
                yield x

    # Count by full trajectories and one common partner per star edge.
    full = []
    for t, x, c in viable(m, k):
        if all(parity(x, s).bit_count() == w for s, w in cuts):
            y = x
            for _ in range(4):
                y = (3 * y + 1) // 2 if y % 2 else y // 2
            for v in lifts:
                full.append((x, y, v, c - A * v % D, t))
    assert len(full) == 270

    def near(a, n):
        return min(a % n, -a % n)

    def matched(a, b):
        x, y, v, _, t = a
        X, Y, z, _, T = b
        if (t - T - (v - z) * (1 << h)) % 27:
            return False
        if near(A * (v - z) - D * (x - X), 16 * D) > 3 * D:
            return False
        B = (3**6) << 5
        return near(A * (v - z) - B * ((y - Y) // 2), 8 * B) <= 4 * D

    direct = sum(sum(matched(a, b) for b in full) ** 8 for a in full)
    exact = sum(x**9 for x in Counter(a[3] for a in full).values())
    assert exact <= direct

    # For fixed anchor lift and local anchor input, count one leaf
    # in each block as a function of its lift. Multiply before summing.
    def options(s, W, end, f, v):
        b = end - s
        L = (3**W - 1).bit_length()
        B = (3 ** (k - W)) << L

        def passes(x, y, z):
            if end == m:

                def endpoint(a):
                    for _ in range(b):
                        a = (3 * a + 1) // 2 if a % 2 else a // 2
                    return a

                return (endpoint(x) - endpoint(y) - (v - z) * (1 << h)) % 3 ** (
                    k - W
                ) == 0
            digit = ((x - y) >> (L - s)) % (1 << (end - L))
            return 3 * near(A * (v - z) - B * digit, B << (end - L)) <= (9 + W) * D

        xs = list(local_inputs(s, W, end, f))
        return [[sum(passes(x, y, z) for y in xs) for z in lifts] for x in xs]

    combined = 0
    for v in lifts:
        blocks = [options(s, w, e, f, v) for (s, w), (e, f) in pairwise(cuts)]
        for choice in product(*blocks):
            combined += sum(prod(parts) for parts in zip(*choice, strict=True)) ** 8
    assert direct == combined
    assert (exact, direct) == (270, 33492679532)
    print("Three-block product equals the joint count on full words at (14,9,13).")


def check_true_hits():
    m, k, h = 12, 8, 5
    q, H = 1 << m, 1 << h
    A = q * H
    count = 0
    for hits in fibers(m, k, h).values():
        if len(hits) < 9:
            continue
        count += 1
        for (v, _, x), (u, _, y) in combinations(hits, 2):
            a, b = x, y
            wa = wb = 0
            for s in range(m):
                W = max(wa, wb)
                g = (3**W - 1).bit_length() - s
                assert g >= 0
                signed = 3 ** (W - wa) * a - 3 ** (W - wb) * b
                base = (1 << s) * 3 ** (k - W)
                for length in range(1, m - s - g + 1):
                    state = (signed >> g) % (1 << length)
                    prediction = (A * (v - u) // (base << g)) % (1 << length)
                    gap = (state - prediction) % (1 << length)
                    assert min(gap, (1 << length) - gap) <= 2 + k // 3
                wa += a % 2
                wb += b % 2
                a = (3 * a + 1) // 2 if a % 2 else a // 2
                b = (3 * b + 1) // 2 if b % 2 else b // 2
    assert count == 11
    print(
        "All available window lengths on all pairs of 11 actual nine-hit fibers passed."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--binaries", action="store_true")
    args = parser.parse_args()
    verify_numerators()
    check_rates()
    check_mixed(args.binaries)
    check_rank_moments()
    check_partitions()
    check_local_conditions()
    check_cycles()
    check_true_hits()
    check_coverage()
    check_profile_product()
