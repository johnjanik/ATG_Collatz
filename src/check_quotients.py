"""Exact checks for quotient populations, the terminal cut and rank estimate."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from math import ceil, comb

from check_increments import read
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs
from check_sieve import viable
from height_kernels import GRID, SCALE
from joint_profiles import blocks
from lift_cycles import problem
from quotient_kernel import BITS, ORDER, START, STOP, TAU, WIDTH
from quotient_populations import CASES, candidates, profile, run
from shared_digits import parity


def check_orders():
    table = list(read("height_pressure"))
    pressure = {(l, t, b): logs(F(num, den))[1] / b for l, t, b, num, den in table}
    pressure[2, 6293071, 64] = F(".004899")
    schedules = defaultdict(list)
    for n, g, i, w, l, u, r in read("quotient_orders"):
        schedules[n].append((g, i, w, l, u, r))
    assert set(schedules) == set(range(5, 20))
    alpha = logs(3)[1]
    assert sum(alpha**j for j in range(1, 5)) < F("15.23")
    rho = PU * logs(SIG / (1 - SIG))[1]
    xmin, xmax = F("15.23"), F("18.982")
    vertices = [(xmax, 0), (xmin, (xmax - xmin) / F("29.2")), (xmin, F(".13"))]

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
    print("Savings for 5 to 19 early blocks:", [round(float(x), 7) for x in results])
    lower = [
        59333,
        43955,
        34622,
        28825,
        25137,
        22808,
        21327,
        20824,
        20905,
        21467,
        22021,
        22590,
        23202,
        23787,
        24360,
    ]
    assert all(v > F(a, 10**4) for v, a in zip(results, lower, strict=True))
    assert results.index(min(results)) + 5 == 12


def check_kernel():
    assert (START, STOP, BITS, WIDTH, GRID, SCALE) == (20, 122, 5, 32, 1 << 42, 1 << 19)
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
    rows = list(read("quotient_kernel"))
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
    eta = F("1.01052527")
    rate = F(".015106")
    print("Depth 122 increment and log rate:", float(b), float(logs(eta)[1]))
    assert b < F(".03736295") and b < (eta - 1) * eta**121 and logs(eta)[1] < rate
    lam = F(".6308")
    assert F(1, 2) < t < lam < PL
    x = SIG * logs(3)[1] - 1
    ex = rate + 2 * q * kl(PU, t)
    er = 2 * q * kl(PU, lam)
    slope = (q - 1) * (1 + F(".000639")) / 2 - ex + er
    assert slope > 0
    moment = 1 + q * (2 * DU - 1) + ex + slope * x
    score = (15 * (95 * F(".933592") + 4 * DU / 3) + 64 * F("16.47758")) / 79
    print(
        "Rank moment, grouping rate and price:",
        float(moment),
        float(score),
        float(3 * score / 2),
    )
    assert (
        moment < F("16.47758")
        and score < F("30.42953")
        and 3 * score / 2 < F("45.64430")
    )


def check_groups():
    assert 1 - DU > F(".05") and DL > 18 * (1 - DL) + F(".04")
    for K, delta, lam, bound, joint_bound in [
        (1, ".286", ".842", ".18998", "-.06035"),
        (2, ".173", ".925", ".10155", "-.06800"),
        (3, ".110", ".963", ".04564", "-.05569"),
        (4, ".057", ".982", ".01237", "-.03255"),
    ]:
        u, v = F(delta), F(lam)
        assert 1 - DL < u < 1 and PU < v < 1
        lo, hi = ((p - u * v) / (1 - u) for p in (PL, PU))
        assert F(".5") < lo < hi < PL
        assert K * (u + (1 - u) * (1 - entropy(hi, 1))) < 1
        gain = (
            u * entropy(v, 1)
            + (1 - u) * (9 * entropy(hi, 1) - 8)
            - (9 * DU - 8)
            - 8 * u * K * (1 - DL)
        )
        joint = u * entropy(v, 0) + (1 - u) * entropy(lo, 0) - DL
        print(
            f"Groups of size {K}: upper joint {float(joint):.7f}, lower separate {float(gain):.7f}"
        )
        assert gain > F(bound) and joint < F(joint_bound)


def moment(hist):
    return sum(r**8 * a for r, a in hist.items())


def check_populations():
    for row in read("joint_profiles"):
        m, k, h, b = row[:4]
        desc = blocks((0, *row[4 : 4 + b], m), (0, *row[8 : 8 + b], k))
        _, n, _, _, _, X, _ = run(m, k, h, desc)
        assert n == row[-5] and moment(X) == row[-1]
    groups = defaultdict(list)
    for row in read("quotient_populations"):
        groups[row[0], row[4]].append(row)
    assert list(groups) == CASES
    for (m, extra), rows in groups.items():
        k, h, j = problem(m)
        desc = profile(m, h, j, k, extra)
        V = (3**k + k * 3**k // (3 << m)) >> h
        header = rows[0][:-3]
        assert header[:7] == (m, k, h, j, extra, len(desc), V)
        n, live, p0, p1 = header[7:]
        assert 0 < live <= 8 * V + 1 and min(p0, p1) > 0
        X, Y = Counter(), Counter()
        for row in rows:
            size, a, b = row[-3:]
            assert row[:-3] == header and size not in X and a % size == 0
            X[size] = a
            Y[size] = b
        assert sum(X.values()) == n * (2 * V + 1) and sum(Y.values()) == n
        assert moment(X) <= (2 * V + 1) * moment(Y) <= 11**8 * moment(X)
        if m <= 60:
            assert run(m, k, h, desc) == (V, n, live, p0, p1, X, Y)
    print("Replayed all 63 earlier profiles. Checked the 22 population histograms.")


def check_direct():
    # Lower the test depth to put more than nine choices in one fiber.
    m, k, h = 12, 8, 4
    D = 3**k
    A = 1 << (m + h)
    V = (D + k * D // (3 << m)) >> h
    lifts = range(-V, V + 1)
    inverse = pow(A, -1, D)
    cs = [c for _, x, c in viable(m, k) if parity(x, 6).bit_count() == 5]
    values = Counter(c - A * v % D for c in cs for v in lifts)
    X = Counter()
    for r in values.values():
        X[r] += r
    assert max(X) == 11

    def admissible(d):
        j = d * inverse % D
        return abs(d) < D and min(j, D - j) <= 2 * V

    Y = Counter(sum(admissible(b - a) for b in cs) for a in cs)
    assert max(Y) == 16
    desc = ((0, 0, 6, 5), (6, 5, 12, 8))
    assert run(m, k, h, desc)[-2:] == (X, Y)
    print("Short test at h=4 reproduced both histograms, with maxima 11 and 16.")


def check_labels():
    m, k, h = 10, 7, 5
    cuts = (0, 3, 7, m)
    D = 3**k
    V = (D + k * D // (3 << m)) >> h
    fibers = defaultdict(list)
    for _, x, c in viable(m, k):
        word = parity(x, m)
        weights = [(word % (1 << s)).bit_count() for s in cuts]
        ds = [3 ** (k - w) for w in weights]
        desc = blocks(cuts, weights)
        constants = []
        for s, w, end, f in desc:
            local = 0
            for bit in range(end - 1, s - 1, -1):
                if word >> bit & 1:
                    local += 3 ** (
                        (word >> (bit + 1)) % (1 << (end - bit - 1))
                    ).bit_count() << (bit - s)
            constants.append(local)
        assert sum((a * ds[i + 1]) << cuts[i] for i, a in enumerate(constants)) == c
        for v in range(-V, V + 1):
            div = [divmod(v << (m + h - s), d) for s, d in zip(cuts, ds, strict=True)]
            labels = []
            for i, (s, w, end, f) in enumerate(desc):
                B = end - s
                rho = (div[i + 1][0] << B) - 3 ** (f - w) * div[i][0]
                assert rho * ds[i + 1] == div[i][1] - (div[i + 1][1] << B)
                labels.append(constants[i] - rho)
            u = c - div[0][1]
            assert sum((a * ds[i + 1]) << cuts[i] for i, a in enumerate(labels)) == u
            fibers[tuple(weights), u].append(labels)
    nonzero = 0
    for (weights, _), lists in fibers.items():
        first = lists[0]
        for y in lists:
            carry = 0
            for i, (s, w, end, f) in enumerate(blocks(cuts, weights)):
                carry, r = divmod(
                    3 ** (f - w) * carry - y[i] + first[i], 1 << (end - s)
                )
                assert r == 0
                nonzero += bool(carry)
            assert carry == 0
    assert nonzero > 0
    print(
        "The signed labels telescope, including examples with nonzero interior carries."
    )


def check_windows():
    for cut, radius, bound in [
        (5, ".21", ".00054"),
        (10, ".10", ".00165"),
        (15, ".04", ".00047"),
        (19, ".005", ".00031"),
        (None, ".0001", ".00005"),
    ]:
        tail = 1 - cut * (1 - DL) if cut else 0
        margin = (1 - DU) * tail - (1 - DL) * entropy(F(radius), 0) + F(".001") / 8
        assert margin > F(bound)
    print("Verified all five exclusions for earlier quotient parities.")


def sign_data(m, k, j):
    """Independently count the two continuations at every legal prefix."""
    data = {}
    for _, x, c in viable(m, k):
        y = x
        w = 0
        for _ in range(min(m, j)):
            w += y % 2
            y = (3 * y + 1) // 2 if y % 2 else y // 2
        parity_bit = y % 2 if j < m else 0
        prefix = 3 ** (k - w) * ((y << min(m, j)) - 3**w * x)
        key = c % (1 << j)
        if key not in data:
            data[key] = [prefix, 0]
        assert data[key][0] == prefix
        data[key][1] += 1 - 2 * parity_bit
    return data


def check_signs():
    # Work modulo N on the actual fixed list. Use a smaller h to exercise
    # both a large population and the high bits of the terminal quotient.
    m, k, h = 9, 6, 4
    D = 3**k
    N = 1 << ((1 + k // 3) * D).bit_length()
    V = (D + k * D // (3 << m)) >> h
    A = 1 << (m + h)
    lifts = range(-V, V + 1)
    R = [v * A % D for v in lifts]
    diffs = [(q, r) for q, r in candidates(m, k, h)]
    assert len(dict(diffs)) == 8 * V + 1
    C = [c for _, x, c in viable(m, k)]
    z = Counter((c - v) % N for c in C for v in R)
    f = Counter((c - q) % N for c in C for q, _ in diffs)
    actual = sum(x**9 for x in z.values())
    assert actual <= sum(x**9 for x in f.values()) <= 6**9 * actual
    pooled = (2 * V + 1) * sum(f[c] ** 8 for c in C)
    assert actual <= pooled <= 11**8 * actual
    previous = F(len(C) * len(diffs), N) ** 9
    counts = Counter({0: len(C)})
    signs = set()
    for j in range(N.bit_length() - 1):
        B = 1 << j
        children = Counter(c % (2 * B) for c in C)
        signed = sign_data(m, k, j)
        upper = F(min(1, F(B * (1 << max(0, m - j)), N)))
        total = 0
        for u in range(B):
            s = b = 0
            by_index = Counter()
            for q, r in diffs:
                left = children[(u + q) % (2 * B)]
                right = children[(u + q + B) % (2 * B)]
                assert left + right == counts[(u + q) % B]
                if left or right:
                    prefix, imbalance = signed[(u + q) % B]
                    quotient, err = divmod(u + q - prefix, B)
                    assert not err and left - right == imbalance * (
                        1 - 2 * (quotient % 2)
                    )
                s += left + right
                b += left - right
                by_index[r] += left - right
            y = F(B * s, N)
            delta = F(B * b, N)
            assert y == F(B * sum(v for x, v in f.items() if x % B == u), N)
            error = F(B, N) ** 2 * sum(v**2 for v in by_index.values())
            assert error <= 2 * upper * y
            signs.add((delta**2 > error) - (delta**2 < error))
            change = ((y + delta) ** 9 + (y - delta) ** 9) / 2 - y**9
            assert 36 * y**7 * delta**2 <= change <= 255 * y**7 * delta**2
            total += change + y**9
        counts = children
        nxt = sum(
            F(B * 2 * v, N) ** 9
            for v in Counter(x % (2 * B) for x in f.elements()).values()
        ) / (2 * B)
        assert previous <= nxt == total / B
        previous = nxt
    assert signs == {-1, 0, 1} and N * previous == sum(x**9 for x in f.values())
    print(
        "Checked all signed changes, both covariance signs and the terminal ninth moment."
    )


def check_cut():
    # The moved cut can precede h. Compute the actual prefix and suffix
    # constants independently by iterating T on the input.
    m = 19
    k, h, _ = problem(m)
    D = 3**k
    N = 1 << ((D + k * D // 3).bit_length())
    V = (D + k * D // (3 << m)) >> h
    sizes = set()
    for t, x, c in viable(m, k):
        s = w = 0
        y = x
        while 3**w < 1 << h:
            s += 1
            w += y % 2
            y = (3 * y + 1) // 2 if y % 2 else y // 2
        sizes.add(s)
        assert s <= h and (1 << h) <= 3**w < (3 << h)
        prefix = (y << s) - 3**w * x
        suffix = (t << (m - s)) - 3 ** (k - w) * y
        R = 3 ** (k - w)
        assert R * prefix + (suffix << s) == c
        for v in range(-V, V + 1):
            rem = (v << (m + h)) % D
            u = (c - rem) % N
            high, a = divmod(u, 1 << s)
            offset, err = divmod(R * prefix - rem - a, 1 << s)
            assert err == 0 and abs(offset) <= N >> s
            assert (offset + pow(1 << s, -1, R) * a + (v << (m + h - s))) % R == 0
            assert (high - offset) % (N >> s) == suffix
    assert len(sizes) > 1 and max(sizes) == h
    print("Terminal quotient checked for all inputs at length 19, cuts", sorted(sizes))


if __name__ == "__main__":
    check_orders()
    check_kernel()
    check_groups()
    check_populations()
    check_direct()
    check_labels()
    check_windows()
    check_signs()
    check_cut()
