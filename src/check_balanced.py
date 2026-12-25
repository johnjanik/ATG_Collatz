"""Certificates for forward sign weighting, the comparison and the rate bounds."""

import csv
import sys
from fractions import Fraction as F
from math import ceil, comb, exp, fsum, log

import forecast_tail
from balanced_arrays import TESTS
from balanced_kernel import OPTIONS, START, STOP
from balanced_model import WIDTHS, bound
from balanced_paths import CASES, HEADER, Path, rows
from check_history import check_anchored, pressure_bounds, schedule_bounds
from check_increments import DATA, read
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs
from height_kernels import GRID, SCALE
from history_arrays import UNIT
from survivor_paths import fibers


def check_constants():
    rho = F(1, 5)
    w = 9 - rho
    b = 2 * SIG - 1
    t = F(".28")
    assert b == F(".272") and t - t**3 / 3 > b
    assert w / 2 * (1 - 11 * b * b - t * t / 6) > F(".76")
    assert rho * (1 - rho) / 2 == F(".08")
    assert 1 / (1 / F(".08") + (11 * b) ** 2 / F(".38")) > F(".027")
    assert 2 * PU - 1 < F(".262")
    assert F(9, 2) * (1 - 9 * F(".262") ** 2 - t * t / 6) > F("1.66")
    log2_lower = sum(F(2, (2 * i + 1) * 3 ** (2 * i + 1)) for i in range(10))
    assert 81 / (4 * F("1.66") * log2_lower) < F("17.60")
    assert F(".0000568") * F("17.60") < F(".001")
    # Binary entropy is decreasing on the two density intervals.
    a = F(".73")
    assert F(1, 2) < 2 * PL - a < 2 * PU - a < a < 1
    gap = (9 * entropy(2 * PU - a, 1) + entropy(a, 1) - 10 * DU) / 2
    print("Comparison lower rate", float(gap))
    assert gap > F(".1577") and DU / (1 - DU) < 19
    assert list(read("balanced_model")) == [bound(b) for b in WIDTHS]


def check_paths():
    with (DATA / "balanced_paths.csv").open() as stream:
        reader = csv.reader(stream)
        assert next(reader) == HEADER
        for prev, cur in zip(reader, rows(CASES), strict=True):
            assert list(map(int, prev[:12])) == cur[:12]
            assert all(
                abs(float(a) - float(b)) < 2e-8
                for a, b in zip(prev[12:], cur[12:], strict=True)
            )

    # Check the integer hit list using direct input determination and T^m.
    for m, k, h, u, profile in CASES:
        if profile:
            continue
        path = Path(m, k, h, u)
        q, d = 1 << m, 3**k
        ix = pow(-d, -1, q)
        exact = []
        for v in range(-path.radius, path.radius + 1):
            shift = (v << (m + h)) % d
            x = ix * (u + shift) % q
            y, w = x, 0
            for j in range(m):
                if y % 2:
                    y = (3 * y + 1) // 2
                    w += 1
                else:
                    y //= 2
                if 3**w < 1 << (j + 1):
                    break
            else:
                if w == k and (q * y - d * x - shift) % (1 << path.n) == u:
                    exact.append(v)
        assert exact == path.hits
    assert len(Path(41, 26, 31, 4204387439860).hits) == 9


def check_tails():
    with (DATA / "forecast_tail.csv").open() as stream:
        reader = csv.reader(stream)
        assert next(reader) == forecast_tail.HEADER
        for prev, cur in zip(reader, forecast_tail.rows(), strict=True):
            assert list(map(int, prev[:10])) == cur[:10]
            assert all(
                abs(float(a) - float(b)) < 2e-8
                for a, b in zip(prev[10:], cur[10:], strict=True)
            )


def high_gain(path, s, trace, ends):
    # Reconstruct the terminal weights directly on all low survivors,
    # then normalize the two conditional laws at every high bit.
    total = sum(n for n, _ in path.rows[s].values())
    weights = {v: path.rows[s][v][0] / total for v in ends}
    for j, _, _, t, _, b, _, _ in trace:
        for v in ends:
            c = path.signs[j][v]
            weights[v] *= (1 + path.beta * b * c) / (1 + t * c)
    omega = fsum(weights.values())
    assert 0 < omega <= 1 + 1e-12
    penalty = -0.8 * log(omega)
    for j in range(path.m, path.n):
        new = {v: a for v, a in weights.items() if ((ends[v] ^ path.u) >> j) & 1 == 0}
        p = len(new) / len(weights)
        w = fsum(new.values()) / fsum(weights.values())
        affinity = p**0.2 * w**0.8 + (1 - p) ** 0.2 * (1 - w) ** 0.8
        step = -log(affinity)
        assert step + 1e-12 >= 0.08 * (2 * (p - w)) ** 2
        penalty += step
        weights = new
    assert set(weights) == set(path.hits)
    return penalty


def check_tree():
    # Exhaustive small tree. This k/m lies outside the rate interval.
    # The weight and path identities are valid for this case as well.
    m, k, h = 9, 6, 4
    n, _, _, groups = fibers(m, k, h)
    total = [0.0] * (m + 1)
    normalized = [0.0] * (m + 1)
    endpoints = {}
    low = [{} for _ in range(m + 1)]
    for u, values in groups.items():
        for v, *_ in values:
            endpoints.setdefault(u % (1 << m), {})[v] = u
        for j in range(m + 1):
            node = low[j].setdefault(u % (1 << j), {})
            for v, w, _, _ in values:
                c = (2 * ((w >> j) & 1) - 1) * (1 - 2 * ((u >> j) & 1))
                count, sign = node.get(v, (0, c))
                assert j == m or sign == c
                node[v] = (count + 1, sign)
    beta = F(2 * k - m, m)
    for u, values in groups.items():
        path = Path(m, k, h, u)
        assert set(path.hits) == {v for v, *_ in values}
        for j in range(m):
            node = low[j][u % (1 << j)]
            assert path.signs[j] == {v: c for v, (_, c) in node.items()}
            assert {v: r[0] for v, r in path.rows[j].items()} == {
                v: r[0] for v, r in node.items()
            }
        for s in range(m + 1):
            scores, _, trace, ref, _, _, _, _, gamma = path.balance(s)
            total[s] += exp(ref - n * log(2))
            penalty = high_gain(path, s, trace, endpoints[u % (1 << m)])
            assert abs(gamma - penalty) < 1e-10
            normalized[s] += exp(ref + penalty - n * log(2))
            # The exponential average removes the unknown last slot exactly.
            power = 8.8
            loss = -power * log(
                fsum(exp(-x / power) for x in scores.values()) / len(values)
            )
            assert abs(loss + ref - 9 * log(len(values))) < 1e-9
            if s == 0:
                for cut in (2, 5, 7):
                    upper = forecast_tail.upper(path, cut, trace)
                    # Use the full candidate list, keeping only the low
                    # prefix and a ternary condition on the integer difference.
                    direct = {}
                    d = 3**k
                    target = u if 3 * u <= k * d else u - (1 << n)
                    for addr, pairs in groups.items():
                        if (addr - u) % (1 << cut):
                            continue
                        exact = addr if 3 * addr <= k * d else addr - (1 << n)
                        for v, w, _, _ in pairs:
                            r = k - (w % (1 << cut)).bit_count()
                            if (exact - target) % 3**r:
                                continue
                            x = fsum(
                                lam * b * (2 * ((w >> j) & 1) - 1 - float(beta))
                                for j, _, _, _, lam, b, _, _ in trace
                            )
                            direct[v] = max(direct.get(v, -float("inf")), x)
                    assert direct.keys() == upper.keys()
                    assert all(abs(upper[v] - x) < 1e-10 for v, x in direct.items())
            if s not in (0, 4):
                continue
            # Rebalance using fractions and the independently grouped hits.
            root = low[s][u % (1 << s)]
            size = sum(r[0] for r in root.values())
            weights = {v: F(a, size) for v, (a, _) in root.items()}
            for j, _, _, t, _, _, _, after in trace:
                before = sum(weights.values())
                node = low[j][u % (1 << j)]
                r = sum(w * node[v][1] for v, w in weights.items()) / before
                clip = max(-beta, min(beta, r))
                assert abs(clip - t) < 1e-12
                for bit in (0, 1):
                    child = low[j + 1].get((u % (1 << j)) + (bit << j), {})
                    new = {
                        v: weights[v]
                        * (1 + beta * node[v][1] * (1 - 2 * bit))
                        / (1 + clip * node[v][1])
                        for v in child
                    }
                    assert sum(new.values()) <= before
                    if bit == (u >> j) & 1:
                        current = new
                weights = current
                assert abs(float(sum(weights.values())) - after) < 1e-12
    assert all(0 < x <= 1 + 1e-9 for x in total)
    assert all(abs(x - 1) < 1e-9 for x in normalized)
    print("Conditional normalization and high-bit penalties verified.")
    print("Reference masses, all ten restarts", *[round(x, 6) for x in total])


def extended_pressure():
    pressure = pressure_bounds()
    table = list(read("balanced_arrays"))
    assert [(r, b, u) for r, u, b, _, _ in table] == [
        (r, b, t * 10000) for r, b, tilts in TESTS for t in tilts
    ]
    for r, u, b, num, upper in table:
        assert (r, u, b) not in pressure and 3 <= r < 9
        t = F(u, 10**7)
        h = (((2 * t) ** r + (2 - 2 * t) ** r) / 2) ** b
        count = 1 << ((r - 1) * b)
        assert 0 < num <= UNIT * count and upper == ceil(h**9 * num / count)
        pressure[r, u, b] = logs(F(upper, UNIT))[1] / b
    return pressure


def check_schedules():
    pressure = extended_pressure()
    lower = [
        [
            594578,
            441930,
            350883,
            294121,
            257756,
            234272,
            219288,
            214711,
            215981,
            221865,
            227683,
            233722,
            240142,
            246301,
            252327,
        ],
        [
            785421,
            583857,
            458158,
            378751,
            326678,
            291471,
            267347,
            249555,
            237316,
            230821,
            229726,
            233722,
            240142,
            246301,
            252327,
        ],
    ]
    for i in (0, 1):
        scores = schedule_bounds(i, pressure, "balanced_orders")
        assert all(x > F(c, 100000) for x, c in zip(scores, lower[i], strict=True))
        print(
            "Worst schedule, coefficient",
            scores.index(min(scores)) + 5,
            float(8 - min(scores)),
        )
    assert 1 + F("4.70274") * (1 - DL) < F("1.23535")


def kernel(q, t, table, rate):
    assert (START, STOP, SCALE, GRID) == (20, 124, 1 << 19, 1 << 42)
    weights = [
        ceil(SCALE * (2 * t) ** j * (2 - 2 * t) ** (START - j))
        for j in range(START + 1)
    ]
    assert (
        sum(comb(START, j) * w * w for j, w in enumerate(weights))
        < 998244353 * 3221225473
    )
    for prime in (998244353, 3221225473):
        assert max(weights) < prime and (prime - 1) % (1 << START) == 0
    assert [(r, i) for r, i, num in table] == [(20, 0)] + [
        (r, 1) for r in range(20, 124)
    ]
    a = 2 * (t * t + (1 - t) ** 2)
    b = 0
    for r, i, num in table:
        assert num > 0
        v = F(num, (1 << r) * GRID**q)
        raw = v if not i else (a**q * b + (2 - a) ** q * v) / 2
        b = F(ceil(raw * (1 << 96)), 1 << 96)
    lo, hi = 10**9, 2 * 10**9
    while hi - lo > 1:
        mid = (lo + hi) // 2
        eta = F(mid, 10**9)
        if b < (eta - 1) * eta**123:
            hi = mid
        else:
            lo = mid
    eta = F(hi, 10**9)
    assert b < (eta - 1) * eta**123
    bound = logs(eta)[1]
    if rate is None:
        rate = bound
    assert bound <= rate
    lam = F(".6308")
    assert F(1, 2) < t < lam < PL
    ex = rate + 2 * q * kl(PU, t)
    er = 2 * q * kl(PU, lam)
    slope = (q - 1) * F("1.000639") / 2 - ex + er
    assert slope > 0
    rank = 1 + q * (2 * DU - 1) + ex + slope * (SIG * logs(3)[1] - 1)
    score = ((32 - q) * (95 * F(".933592") + 4 * DU / 3) + 64 * rank) / (96 - q)
    print("kernel", q, *[float(x) for x in (b, eta, bound, rank, score, 3 * score / 2)])
    return b, eta, rank, score


def check_kernels():
    rows = list(read("balanced_kernel"))
    assert [row[0] for row in rows] == [q for q, _, _, _ in OPTIONS for _ in range(105)]
    rates = [".00884417", ".01289405", ".00923732"]
    bounds = [".013070255", ".026951345", ".014118533"]
    grid = [1006149135, 1008977528, 1006423362]
    ranks = ["16.470736", "17.400437", "18.333600"]
    groups = ["30.423986", "30.423562", "30.426006"]
    prices = ["45.63598", "45.63535", "45.63901"]
    for i, (q, t, bits, width) in enumerate(OPTIONS):
        table = [(r, l, v) for j, r, l, v in rows if q == j]
        b, eta, rank, score = kernel(q, t, table, F(rates[i]))
        assert b < F(bounds[i]) and eta == F(grid[i], 10**9)
        assert F(bounds[i]) < (eta - 1) * eta**123
        assert rank < F(ranks[i]) and score < F(groups[i])
        rounded = ((32 - q) * (95 * F(".933592") + 4 * DU / 3) + 64 * F(ranks[i])) / (
            96 - q
        )
        assert rounded < F(groups[i]) and 3 * F(groups[i]) / 2 < F(prices[i])


if __name__ == "__main__":
    check_constants()
    check_tree()
    check_paths()
    check_tails()
    check_schedules()
    check_kernels()
    if "--binaries" in sys.argv:
        for r, b in [(3, 4), (4, 3), (5, 3), (6, 2), (7, 2), (8, 2)]:
            check_anchored(r, b, 9)
        print("Short odd and even arrays agree with exhaustive ordered shifts.")
