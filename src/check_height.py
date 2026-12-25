"""Check the height-aware joint window count, transitions, and exponents."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import accumulate, product
from math import ceil, comb, isqrt, lcm

from check_increments import read
from check_lift_ranks import density
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs
from check_sieve import viable
from height_kernels import BITS, GRID, PARAMS, SCALE, START, STOP, WIDTH, lists, total
from height_pressure import parameters
from joint_profiles import CASES, count, profiles
from shared_digits import parity

RATE = {9: F(".004899"), 17: F(".016472")}


def verify_schedules():
    table = list(read("height_pressure"))
    assert [r[:3] for r in table] == parameters()
    assert len(table) == 120
    pressure = {(l, t, b): logs(F(num, den))[1] / b for l, t, b, num, den in table}
    pressure[2, 6293071, 64] = RATE[9]
    assert PARAMS[9] == F(".6293071") and RATE[9] == F(".004899")
    schedules = defaultdict(list)
    for critical, n, g, i, a, l, u, r in read("height_orders"):
        schedules[critical, n].append((g, i, a, l, u, r))
    assert set(schedules) == set(product([0, 1], range(5, 20)))
    assert DL / (1 - DL) > F("18.982") and DU / (1 - DU) < 19
    alpha = logs(3)[1]
    assert sum(alpha**i for i in range(4)) < F("15.23")
    xmax = alpha * SIG - 1
    assert entropy(SIG, 1) > F("15.23") * (alpha * SIG - entropy(SIG, 1))
    assert xmax / (1 - DU + (1 + PL * logs(PL / (1 - PL))[0]) * xmax) < F(".13")
    rho = PU * logs(SIG / (1 - SIG))[1]
    assert (DU + rho) / (1 - DU) < F("29.2")

    @cache
    def option(l, u, r):
        x = F(u, 10**7)
        assert F(1, 2) < x < 1 and l >= 2
        lo, hi = logs(x / (1 - x))
        kappa = 1 + logs(1 - x)[0] + PL * lo
        return (
            F(8, l),
            9 * PL * lo,
            9 * PU * hi,
            9 * kappa - pressure[l, u, r] / l - (1 - DL),
        )

    worst = [[], []]
    for (critical, n), rows in sorted(schedules.items()):
        gamma = F(rows[0][0], 10**8)
        mass = [0] * (n + 1)
        costs, tlo, thi, gains = ([0] * (n + 1) for _ in range(4))
        for g, i, a, l, u, r in rows:
            assert 0 <= i <= n and a > 0 and F(g, 10**8) == gamma >= 0
            mass[i] += a
            for lst, val in zip((costs, tlo, thi, gains), option(l, u, r), strict=True):
                lst[i] += val * F(a, 10**8)
        assert set(mass) == {10**8} and sum(costs) <= 8
        # A lower certified gain can always be decreased.
        gains[n - 1] = min(gains[n - 1], gamma)
        for i in range(1, n + 1):
            diff = tlo[i - 1] - thi[i] - costs[i]
            if i < n:
                diff += gains[i] - gamma
            assert diff >= 0, (critical, n, i, float(diff))
        base = F("18.982")
        bound = sum(gains) + gamma * (base - n)
        if not critical:
            bound += min(0, tlo[n] + costs[n] - gains[n] - rho - F("29.2") * gamma) * F(
                ".13"
            )
        worst[critical].append((bound, n))
    for j, vals in enumerate(worst):
        print(j, [(n, round(float(g), 6)) for g, n in vals])
    assert min(worst[0])[0] > F("2.0764")
    assert min(worst[1])[0] > F("2.2262")
    assert 1 + (7 - F("2.2262")) * (1 - DL) < F("1.23891")
    return worst


def check_kernels():
    assert (START, STOP, BITS, WIDTH, GRID, SCALE) == (19, 64, 5, 16, 1 << 42, 1 << 19)
    for prime, root in ((998244353, 3), (3221225473, 5)):
        assert all(prime % i for i in range(2, isqrt(prime) + 1))
        assert (
            pow(root, (prime - 1) // 2, prime) == prime - 1
            and (prime - 1) % (1 << START) == 0
        )
    assert PARAMS == {9: F(".6293071"), 17: F(".5985")}
    table = list(read("height_kernels"))
    assert len(table) == 2 * (STOP - START + 1)
    for q, t in PARAMS.items():
        rows = [
            (r, i, n) for l, u, v, r, i, n in table if l == q and F(u, v) == t and n > 0
        ]
        assert [(r, d) for r, d, _ in rows] == [(START, 0)] + [
            (r, 1) for r in range(START, STOP)
        ]
        weights = [
            ceil(SCALE * (2 * t) ** i * (2 - 2 * t) ** (START - i))
            for i in range(START + 1)
        ]
        assert max(weights) < 998244353
        assert (
            sum(comb(START, i) * x**2 for i, x in enumerate(weights))
            < 998244353 * 3221225473
        )
        a = 2 * (t * t + (1 - t) ** 2)
        b = 0
        for r, i, num in rows:
            v = F(num, GRID**q * (1 << r))
            raw = v if not i else (a**q * b + (2 - a) ** q * v) / 2
            b = F(ceil(raw * (1 << 96)), 1 << 96)
        rho = {9: F("1.00340143"), 17: F("1.01148281")}[q]
        assert b < {9: F(".00421278"), 17: F(".02357404")}[q]
        assert b < (rho - 1) * rho**63 and logs(rho)[1] < RATE[q]
        print(
            f"Order {q}, depth 64 increment bound {float(b):.10f} (rounded), log growth below {float(RATE[q]):.6f}."
        )


def check_price():
    q, t = 17, PARAMS[17]
    lam = F(".6308")
    assert F(1, 2) < t < lam < PL
    x = SIG * logs(3)[1] - 1
    delta = F(".000639")
    assert 2 * delta == F(".001267") + F(".000011")
    ex = RATE[q] + 2 * q * kl(PU, t)
    er = 2 * q * kl(PU, lam)
    slope = (q - 1) * (1 + delta) / 2 - ex + er
    assert slope > 0
    moment = 1 + q * (2 * DU - 1) + ex + slope * x
    group = 95 * F(".933592") + 4 * DU / 3
    assert moment < F("16.48668"), float(moment)
    score = (15 * group + 64 * F("16.48668")) / 79
    assert score < F("30.436902") and 3 * score / 2 < F("45.65536")
    print("Rank moment < 16.48668, grouping rate < 30.436902, price < 45.65536.")


def check_gaps():
    # A profile of height .175 times the width of either ramp.
    z = F(".175")
    cost = 2 * DU - entropy((1 + z) * PU, 1) - entropy((1 - z) * PU, 1)
    assert PL * (1 - z) > F(".5") and PU * (1 + z) < 1

    def slope(x, i):
        return logs((1 - x) / x)[i]

    assert 2 * slope(PL, 1) - slope(SIG + PU * z, 0) - slope(SIG - PL * z, 0) < F(".16")
    assert 8 * z - 9 * cost > F(".7122")
    assert F(".7122") * F(".00141") > F(".001")
    assert F(".3561") > F("5.7738") * (1 - DL) + F(".0671")
    print(
        "Verified lower slope .7122 at an interior cut and gap above .0671 at halfway."
    )


def check_joint():
    # One order for the twenty blocks of a low profile.
    _, _, b, num, den = next(
        r for r in read("height_pressure") if r[:3] == (20, 5430000, 4)
    )
    tau = F(".543")
    kappa = 1 + logs(1 - tau)[0] + PL * logs(tau / (1 - tau))[0]
    gain = 9 * kappa - logs(F(num, den))[1] / (b * 20) - (1 - DL)
    assert gain > F(".16178") and 8 * (1 - DL) - gain < F(".23858")
    # Actual-lift lower bounds on the separate norms. Both ending densities
    # exceed 1/2, so entropy is decreasing over each interval.
    for delta, lam in [(F(".29"), F(".84")), (F(".05"), F(".96"))]:
        lo, hi = ((p - delta * lam) / (1 - delta) for p in (PL, PU))
        assert F(".5") < lo < hi < PL
        start_low, start_high = entropy(lam, 1), entropy(lam, 0)
        end_low, end_high = entropy(hi, 1), entropy(lo, 0)
        rare = DL * (DL - delta * start_high - (1 - delta) * end_high)
        local = delta * start_low + (1 - delta) * (9 * end_low - 8)
        assert local > 9 * DU - 8
        separated = DL * (local - (9 * DU - 8)) - 8 * delta * (1 - DL)
        room = 1 - DL - delta * DL
        if delta == F(".29"):
            assert room < 0 and rare > F(".05724") and separated > F(".17464")
        else:
            assert 1 - DU - delta * DU > F(".00254")
            assert 8 * room - rare < F("-.00198") and separated > F(".06670")
    print("Low profiles and both common-prefix obstructions passed.")


def check_profiles():
    # Independent forward orbits, without local constants or transitions.
    m, k, h = 19, 12, 18
    A, D = 1 << (m + h), 3**k
    V = (D + k * D // (3 << m)) >> h
    counts = defaultdict(Counter)
    for _, x, c in viable(m, k):
        word = parity(x, m)
        for _, times in CASES:
            weights = tuple((word % (1 << s)).bit_count() for s in times)
            for v in range(-V, V + 1):
                counts[times, weights][c - A * v % D] += 1
    for row in read("joint_profiles"):
        assert row[:3] == (m, k, h)
        b = row[3]
        ts, ws = row[4 : 4 + b], row[8 : 8 + b]
        values = counts.pop((ts, ws))
        words, bins, equal, joint, exact = row[-5:]
        assert words * (2 * V + 1) == sum(values.values())
        assert exact == sum(v**9 for v in values.values())
        assert (
            max(equal, exact) <= joint and equal * bins**8 >= sum(values.values()) ** 9
        )
    assert not counts
    print("Verified the 63 exact profile counts by forward iteration.")


def check_stars():
    # Read both members of each edge from the original paths.
    m, k, h = 10, 7, 9
    A, D = 1 << (m + h), 3**k
    V = (D + k * D // (3 << m)) >> h
    points = defaultdict(list)
    times = (3, 7)
    for t, x, c in viable(m, k):
        traj = [x]
        weights = [0]
        while len(traj) <= m:
            a = traj[-1]
            weights.append(weights[-1] + a % 2)
            traj.append((3 * a + 1) // 2 if a % 2 else a // 2)
        assert traj[-1] == t
        for v in range(-V, V + 1):
            points[tuple(weights[s] for s in times)].append((v, traj, c - A * v % D))

    for desc in profiles(m, k, times):

        def passes(a, b, desc=desc):
            v, y, _ = a
            u, z, _ = b
            for s, w, end, _ in desc:
                if end == m:
                    return (y[m] - z[m] - ((v - u) << h)) % 3 ** (k - w) == 0
                L = (3**w - 1).bit_length()
                if L >= end:
                    continue
                mod = 3 ** (k - w) << end
                rem = A * (v - u) - (3 ** (k - w) << L) * (
                    (y[s] - z[s]) // (1 << (L - s))
                )
                if 3 * min(rem % mod, (-rem) % mod) > (9 + w) * D:
                    return False

        group = points.pop(tuple(d[1] for d in desc[1:]))
        joint = sum(sum(passes(a, b) for b in group) ** 8 for a in group)
        exact = sum(v**9 for v in Counter(c for _, _, c in group).values())
        assert count(m, k, h, desc)[-2:] == (joint, exact)
    assert not points
    print("Short star products and carried transitions agree with direct pair tests.")


def direct_kernel(r, t, d):
    n = 1 << r
    f = density(r, t)
    # Remove the common denominator during the quadratic calculation.
    scale = t.denominator**r
    z = [int(a * scale) for a in f]
    assert sum(z) == n * scale
    y = [z[(3**d * x) % n] for x in range(n)]
    inv = pow(3**d, -1, n)
    return [
        F(sum(a * y[(x + i * inv) % n] for x, a in enumerate(z)), n * scale**2)
        for i in range(n)
    ]


def quadratic(values):
    # The input vector is a density. Clear denominators before the pair sum.
    n = len(values)
    den = lcm(*(z.denominator for z in values))
    a = [int(z * den) for z in values]
    return [
        F(sum(u * v for u, v in zip(a, a[i:] + a[:i], strict=True)), n * den * den)
        for i in range(n)
    ]


def check_transfer():
    q, lam, t = 17, F(".6308"), PARAMS[17]
    # Use short weights outside the narrow asymptotic range to exercise a
    # nonempty low part, several integer lifts, and an incomplete prefix law.
    for m, k in ((8, 6), (9, 7), (10, 8)):
        D, Q = 3**k, 1 << m
        j = D.bit_length() - 1 - m
        b = 2 * j
        B = 1 << b
        assert 0 < b < m
        low = density(b, lam)
        for x in range(B):
            if any(3 ** parity(x, i).bit_count() < 1 << i for i in (j, b)):
                low[x] = F(0)
        c = quadratic(low)
        high = density(m - b, t)
        f = []
        for x in range(Q):
            y = x
            for _ in range(b):
                y = (3 * y + 1) // 2 if y % 2 else y // 2
            f.append(low[x % B] * high[y % (Q // B)])
        corr = quadratic(f)
        assert all(not v or c[z % B] for z, v in enumerate(corr))
        actual = sum(v**q / c[z % B] ** (q - 1) for z, v in enumerate(corr) if v)
        assert actual <= B * sum(v**q for v in quadratic(high))

        reps = {}
        for a, x, _ in viable(m, k):
            reps.setdefault(a % Q, x)
        rows = defaultdict(Counter)
        diffs = Counter()
        for (a, x), (a2, y) in product(reps.items(), repeat=2):
            z = (x - y) % Q
            rows[(a - a2) % Q][z] += 1
            diffs[z] += 1
        assert diffs and all(c[z % B] > 0 for z in diffs)
        left = right = 0
        for a, row in rows.items():
            radius = ceil(F(3 * D, Q)) + 2
            supp = {
                (Q * (a + Q * v) // D + e) % Q
                for v in range(-radius, radius + 1)
                for e in range(-m - 2, m + 3)
            }
            assert row.keys() <= supp
            mass = sum(c[z % B] for z in supp)
            left += sum(row.values()) ** q
            right = max(right, mass)
        assert left <= right ** (q - 1) * sum(
            v**q / c[z % B] ** (q - 1) for z, v in diffs.items()
        )
    print(
        "Verified the weighted pair transfer and conditional high moments for three short laws."
    )


def check_recursion():
    t = F(".5985")
    low = [[F(1)]] * 10
    for r in range(1, 8):
        n = 1 << (r - 1)
        cur = []
        for d in range(10 - r):
            exact = direct_kernel(r, t, d)
            cur.append(exact)
            for y, z in enumerate(exact):
                if y % 2:
                    first = low[d + 1][((3 * y + 1) // 2) % n]
                    second = (
                        low[d - 1][((y - 3 ** (d - 1)) // 2) % n]
                        if d
                        else low[1][((1 - 3 * y) // 2) % n]
                    )
                    assert z == 2 * t * (1 - t) * (first + second)
                else:
                    assert (
                        z
                        == 2 * (1 - t) ** 2 * low[d][y // 2]
                        + 2 * t**2 * low[d][((3 * y + 1 - 3**d) // 2) % n]
                    )
        low = cur
    print("Verified both changes of slope directly through seven bits.")


def check_binary():
    for q, t in PARAMS.items():
        for (r, d), rows in lists(t, start=4, stop=10, bits=2, width=2):
            exact = direct_kernel(r, t, d)
            n = 1 << (r - 1)
            for h in range(4):
                for i in (0, 1):
                    upper = [
                        F(row[4 + i], GRID)
                        for row in rows
                        if row[2] == h
                        for _ in range(row[3])
                    ]
                    actual = [
                        abs(exact[j] + (-1) ** i * exact[j + n]) / 2
                        for j in range(h, n, 4)
                    ]
                    assert upper == sorted(upper, reverse=True)
                    assert all(
                        a <= b
                        for a, b in zip(
                            accumulate(sorted(actual, reverse=True)),
                            accumulate(upper),
                            strict=True,
                        )
                    )
            gain = sum(
                (a**q + b**q - 2 * ((a + b) / 2) ** q)
                for a, b in zip(exact[:n], exact[n:], strict=True)
            )
            assert gain <= F(total(rows, q, r), GRID**q)
    print("Direct correlations verify every short upper list by partial sums.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--binaries", action="store_true")
    args = parser.parse_args()
    check_kernels()
    verify_schedules()
    check_price()
    check_transfer()
    check_gaps()
    check_joint()
    check_profiles()
    check_stars()
    check_recursion()
    if args.binaries:
        check_binary()
