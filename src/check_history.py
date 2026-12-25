"""Check survivor inequalities, cyclic array certificates and the ATG rates."""

import csv
import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import ceil, comb, fsum, log, log2

from check_increments import DATA, read
from check_shared import DL, DU, PL, PU, SIG, kl, logs
from height_kernels import GRID, SCALE
from history_arrays import BASE, UNIT, generate, parameters
from history_kernel import BITS, ORDER, START, STOP, TAU, WIDTH
from shared_digits import parity
from survivor_paths import CASES, COLUMNS, fibers, run


def check_entropy():
    # atanh(1/3) = ln(2) / 2
    lo = sum(F(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(16))
    hi = lo + F(18, 8 * 33 * 3**33)
    glow, ghigh = 1 / (2 * hi), 1 / (2 * lo)
    start = F(".2618")
    assert start < 2 * PL - 1 < 2 * PU - 1 < 2 * SIG - 1 == F(".272")
    x = F(".54")
    for z, minimum, full, cost in [
        (0, "10.465", "12.938", "0"),
        (F(1, 8), "15.538", "20.670", ".02254"),
        (F(1, 5), "21.910", "32.226", ".03606"),
    ]:
        c = 1 - z
        assert 9 * x**4 < c and 9 * start * x > c
        assert z * glow / 4 >= F(cost)
        for beta, upper in [(2 * PU - 1, minimum), (2 * SIG - 1, full)]:
            assert 0 < 81 * ghigh * beta**2 / (c - 9 * beta**2) < F(upper)
        for g in [glow, ghigh]:
            a = 9 * g * c / (c - 9 * start**2)
            assert a * (1 - start) ** 2 > F("9.233")
            p = [
                a * start**2 + 7 * c * g / 6,
                -2 * a * start,
                a - 9 * g,
                0,
                -9 * (1 - g),
            ]
            # Substitute lambda = x+(1-x)t before changing basis.
            coeff = [
                (1 - x) ** j
                * sum(comb(k, j) * p[k] * x ** (k - j) for k in range(j, 5))
                for j in range(5)
            ]
            bernstein = [
                sum(coeff[j] * F(comb(i, j), comb(4, j)) for j in range(i + 1))
                for i in range(5)
            ]
            assert min(bernstein) > F(".046")
    assert F(".001") / F("10.465") > 2 * F(".0000477")
    assert 8 * F(".00006") + F("12.938") * F(".00004") == F(".00099752")
    assert F(".000019") < F(".00004") / 2
    assert F("10.465") * F(".0000955") < F(".001")
    assert 36 * (2 * PL * (1 - PL) - F(".0000477")) < F("16.7641")
    print("Local inequality and survivor thresholds verified.")


def check_arrays(pressure):
    rows = list(read("history_arrays"))
    assert len(rows) == 107 and [row[:3] for row in rows] == parameters()
    for order, u, b, num, upper in rows:
        r, d = sorted((9, order))
        assert r % 2 and (order, u, b) not in pressure
        x = F(2 * u, 10**7)
        h = ((x**r + (2 - x) ** r) / 2) ** b
        count = 1 << (b * (r - 1))
        assert 0 < num <= UNIT * count
        assert upper == ceil(h**d * num / count)
        pressure[order, u, b] = logs(F(upper, UNIT))[1] / b


def check_binary():
    # Fix shift zero in slot one. Enumerate ordered shifts, with no sorting,
    # and compare with zero-sum representatives computed by the C++ program.
    for r, b, d in [(3, 4, 9), (5, 3, 9), (7, 2, 9), (9, 2, 9), (9, 2, 17)]:
        check_anchored(r, b, d)
    print("Short zero-sum array counts agree with exhaustive anchored sums.")


def check_anchored(r, b, d):
    tilt = 5921357
    ((num, bound),) = generate(r, b, [(d, tilt)])
    n = 1 << b
    x = F(2 * tilt, 10**7)
    h = ((x**r + (2 - x) ** r) / 2) ** b
    weights = [x**i * (2 - x) ** (b * r - i) for i in range(b * r + 1)]
    vals = [ceil(v * BASE / h) for v in weights]
    digits = [parity(i, b).bit_count() for i in range(n)]
    total = 0
    exact = 0

    @cache
    def evaluate(seq):
        v = min(UNIT, sum(vals[i] for i in seq) * (UNIT // (BASE * n)))

        def rounded(k):
            if k == 1:
                return v
            return (rounded(k // 2) ** 2 + UNIT - 1) // UNIT

        # Multiply the binary powers from small to large.
        power = UNIT
        for j in range(d.bit_length()):
            if (d >> j) & 1:
                power = (power * rounded(1 << j) + UNIT - 1) // UNIT
        return power, (sum(weights[i] for i in seq) / n) ** d

    for rest in product(range(n), repeat=r - 1):
        indices = tuple(
            sorted(digits[i] + sum(digits[(i + a) % n] for a in rest) for i in range(n))
        )
        v, true = evaluate(indices)
        total += v
        exact += true
    assert total == num and exact / n ** (r - 1) <= bound


def pressure_bounds():
    table = list(read("height_pressure"))
    pressure = {(l, t, b): logs(F(num, den))[1] / b for l, t, b, num, den in table}
    pressure[2, 6293071, 64] = F(".004899")
    check_arrays(pressure)
    return pressure


def schedule_bounds(critical, pressure, name):
    schedules = defaultdict(list)
    for flag, n, g, i, w, l, u, r in read(name):
        assert flag in (0, 1)
        if flag != critical:
            continue
        schedules[n].append((g, i, w, l, u, r))
    assert set(schedules) == set(range(5, 20))
    alpha = logs(3)[1]
    assert sum(alpha**j for j in range(1, 5)) < F("15.23")
    rho = PU * logs(SIG / (1 - SIG))[1]
    xmin, xmax = F("15.23"), F("18.982")
    vertices = [(xmax, 0), (xmin, (xmax - xmin) / F("29.2")), (xmin, F(".13"))]

    if critical:
        vertices = vertices[:1]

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

    results = []
    for n, rows in sorted(schedules.items()):
        gamma = F(rows[0][0], 10**8)
        mass = [0] * (n + 1)
        c, tlo, thi, a = ([0] * (n + 1) for _ in range(4))
        for g, i, w, l, u, r in rows:
            assert 0 <= i <= n and w > 0 and F(g, 10**8) == gamma >= 0
            mass[i] += w
            for lst, val in zip((c, tlo, thi, a), option(l, u, r), strict=True):
                lst[i] += val * F(w, 10**8)
        assert set(mass) == {10**8} and sum(c) <= 8
        assert a[n - 1] <= gamma
        for i in range(1, n + 1):
            assert tlo[i - 1] - thi[i] - c[i] + a[i] - gamma >= 0
        results.append(
            min(
                sum(a) + gamma * (h - n) + y * (tlo[n] + c[n] - a[n] - rho)
                for h, y in vertices
            )
        )
    return results


def check_orders(critical, pressure):
    results = schedule_bounds(critical, pressure, "history_orders")
    print("Savings for 5 to 19 early blocks:", [round(float(x), 7) for x in results])
    lower = [
        [
            59457,
            44160,
            35028,
            29330,
            25692,
            23354,
            21860,
            21394,
            21514,
            22100,
            22678,
            23277,
            23915,
            24528,
            25129,
        ],
        [
            78542,
            58385,
            45777,
            37818,
            32596,
            29064,
            26659,
            24883,
            23658,
            23002,
            22889,
            23277,
            23915,
            24528,
            25129,
        ],
    ][critical]
    assert all(v > F(a, 10000) for v, a in zip(results, lower, strict=True))
    assert results.index(min(results)) + 5 == [12, 15][critical]
    assert 8 - F(min(lower), 10000) == F(["5.8606", "5.7111"][critical])
    assert 1 + F("4.7111") * (1 - DL) < F("1.23577")


def check_kernel():
    assert (START, STOP, BITS, WIDTH, GRID, SCALE) == (20, 124, 6, 64, 1 << 42, 1 << 19)
    q, t = ORDER, TAU
    assert q == 17 and t == F(".5997")
    weights = [
        ceil(SCALE * (2 * t) ** i * (2 - 2 * t) ** (START - i))
        for i in range(START + 1)
    ]
    for prime in (998244353, 3221225473):
        assert (prime - 1) % (1 << START) == 0 and max(weights) < prime
    assert (
        sum(comb(START, i) * x * x for i, x in enumerate(weights))
        < 998244353 * 3221225473
    )
    rows = list(read("history_kernel"))
    assert [(r, d) for r, d, _ in rows] == [(START, 0)] + [
        (r, 1) for r in range(START, STOP)
    ]
    a = 2 * (t * t + (1 - t) ** 2)
    b = 0
    for r, i, num in rows:
        assert num > 0
        v = F(num, GRID**q * (1 << r))
        raw = v if not i else (a**q * b + (2 - a) ** q * v) / 2
        b = F(ceil(raw * (1 << 96)), 1 << 96)
    eta = F("1.00678805")
    rate = F(".009760")
    print("Depth 124 increment and log rate:", float(b), float(logs(eta)[1]))
    assert b < F(".01559965") and b < (eta - 1) * eta**123 and logs(eta)[1] < rate
    lam = F(".6308")
    assert F(1, 2) < t < lam < PL
    x = SIG * logs(3)[1] - 1
    ex = rate + 2 * q * kl(PU, t)
    er = 2 * q * kl(PU, lam)
    slope = (q - 1) * (1 + F(".000639")) / 2 - ex + er
    assert slope > 0
    moment = 1 + q * (2 * DU - 1) + ex + slope * x
    score = (15 * (95 * F(".933592") + 4 * DU / 3) + 64 * F("16.472277")) / 79
    print(
        "Rank moment, grouping rate and price:",
        float(moment),
        float(score),
        float(3 * score / 2),
    )
    assert (
        moment < F("16.472277")
        and score < F("30.425234")
        and 3 * score / 2 < F("45.63786")
    )


def check_witness():
    # Recompute the signed pairs directly, before dropping failed indices.
    n, radius, count, hits = fibers(12, 8, 5)
    target = 6497
    final = {v for v, *_ in hits[target]}
    assert sorted(final) == [-197, -194, -189, -30, -21, -8, 153, 159]
    size = (2 * radius + 1) * count
    assert n == 15 and size**1000 > 1 << (
        12 + 1000 * n
    )  # K < 1, hence every d_j is zero
    positive = []
    for j in range(n):
        delta = defaultdict(int)
        num = 0
        for u, values in hits.items():
            if (u ^ target) % (1 << j):
                continue
            num += len(values)
            for v, *_ in values:
                delta[v] += 1 - 2 * ((u >> j) & 1)
        if (num**8 * size) ** 1000 <= 1 << (12 + 1000 * (9 * n - 8 * j)):
            continue
        total = sum(a * b for i, a in delta.items() for l, b in delta.items() if i != l)
        same = sum(delta[i] * delta[l] for i in final for l in final if i != l)
        if total > 0:
            positive.append((j, total, same))
    assert positive == [
        (1, 5014150, 404600),
        (7, 798, 236),
        (8, 4, -8),
        (10, 6, 6),
        (12, 4, 56),
        (13, 56, 56),
        (14, 56, 56),
    ]


def check_stopping():
    # A tree partition at the first nontrivial rise. Keep the leaves of
    # different lengths and test the stopped inequality on their joint mass.
    m, k, h = 19, 12, 18
    n, radius, count, hits = fibers(m, k, h)
    candidates = [(u, w) for u, values in hits.items() for _, w, *_ in values]
    assert len(candidates) == count * (2 * radius + 1)
    sigma = k / m
    beta = 2 * sigma - 1
    gamma = 1 / (2 * log(2))
    y0 = len(candidates) / 2**n
    b0 = log2(2 * radius + 1) - n - k * log2(sigma) - (m - k) * log2(1 - sigma)
    leaves = []

    def visit(j, values, score):
        if not values:
            return
        y = len(values) * 2 ** (j - n)
        if j == m or y > 4 * y0:
            variance = sum(
                (sum(2 * ((w >> i) & 1) - 1 for _, w in values) / len(values) - beta)
                ** 2
                for i in range(j)
            )
            leaves.append((j, y, score, variance, len(values)))
            return
        child = [[], []]
        for u, w in values:
            child[(u >> j) & 1].append((u, w))
        new = score + ((len(child[0]) - len(child[1])) / len(values)) ** 2
        for group in child:
            visit(j + 1, group, new)

    visit(0, candidates, 0)
    assert sum(row[-1] for row in leaves) == len(candidates)
    assert len({row[0] for row in leaves}) >= 3
    for z in (0, 1 / 8, 1 / 5):
        c = 81 * gamma * beta**2 / (1 - z - 9 * beta**2)
        mass = fsum(
            y ** (9 + z / 2) * 2 ** (-j + z * gamma * score / 4 - c * var)
            for j, y, score, var, _ in leaves
        )
        assert log2(mass) <= 9 * b0 + z / 2 * log2(y0) + 1e-10


def check_paths():
    with (DATA / "survivor_paths.csv").open() as stream:
        reader = csv.reader(stream)
        assert next(reader) == COLUMNS
        for case, row in zip(CASES, reader, strict=True):
            recomputed = run(*case)
            assert [int(x) for x in row[:10]] == recomputed[:10]
            assert all(
                abs(float(x) - float(y)) < 2e-8
                for x, y in zip(row[10:], recomputed[10:], strict=True)
            )
    print("Six survivor histograms and entropy identities verified.")


if __name__ == "__main__":
    check_entropy()
    check_witness()
    check_stopping()
    check_paths()
    pressures = pressure_bounds()
    check_orders(0, pressures)
    check_orders(1, pressures)
    check_kernel()
    if "--binaries" in sys.argv:
        check_binary()
