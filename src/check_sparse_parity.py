"""Independent scalar histories, polynomial checks and replay of registered summaries."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb

import sparse_parity as s
from sparse_parity_bounds import cells, rates

MASK = (1 << 64) - 1


def stream(seed):
    state = [seed]
    for i in range(1, 312):
        x = state[-1]
        state.append((6364136223846793005 * (x ^ (x >> 62)) + i) & MASK)
    while True:
        for i in range(312):
            y = state[i] & 0xFFFFFFFF80000000 | state[(i + 1) % 312] & 0x7FFFFFFF
            x = state[(i + 156) % 312] ^ (y >> 1) ^ ((y & 1) * 0xB5026F5AA96619E9)
            state[i] = x
            x ^= (x >> 29) & 0x5555555555555555
            x ^= (x << 17) & 0x71D67FFFEDA60000
            x ^= (x << 37) & 0xFFF7EEE000000000
            yield x ^ (x >> 43)


def draw(gen, n, r):
    # Lazy version of the permutation in the registration.
    updates = {}
    out = []
    for i in range(r):
        u = next(gen)
        while u < 2**64 % (n - i):
            u = next(gen)
        j = i + u % (n - i)
        out.append(updates.get(j, j))
        updates[j] = updates.get(i, i)
    return tuple(out)


@cache
def proposed_weight(m, t):
    u = (m + t) // 2
    while pow(3, u) < 1 << (2 * m):
        u += 1
    return u - m + t // 2


def propose(m, gen, t):
    u = proposed_weight(m, t)
    # Generate the affine correction one step at a time.
    zeros = set(draw(gen, t, t - u))
    slope = 1
    C = 0
    for i in range(t):
        if i not in zeros:
            slope *= 3
            C = C * 3 + (1 << i)
        if slope.bit_length() <= i + 1:
            return None
    assert slope == 3**u
    return (1 << m) + (-C * pow(slope, -1, 1 << t)) % (1 << t)


def path(m, x):
    slope = 1
    for i in range(2 * m):
        if x & 1:
            slope *= 3
            x = 3 * x + 1
        x >>= 1
        if slope.bit_length() <= i + 1:
            return None
    if slope**5 >= 3 ** (7 * m):
        return None
    Y = x
    bits = []
    for i in range(2 * m):
        bits.append(x & 1)
        x = (3 * x + 1) >> 1 if x & 1 else x >> 1
    return Y, x, bits


def verify_population(key, starts, hist, pop, masks=()):
    totals = [0, 0, 0]
    votes = [0] * len(masks)
    h = Counter()
    for lift, x in enumerate(starts):
        v = path(key[0], x)
        if v is None:
            continue
        Y, Z, bits = v
        h[sum(bits)] += 1
        if key == (3000, "family", 12) and sum(bits) == 3190:
            assert lift == 1009
            print("Replayed weight 3190 in family 12 at zero-based lift", lift)
        for i, a in enumerate([x, Y, Z]):
            totals[i] += a
        for i, ((a, b), _) in enumerate(masks):
            votes[i] += 1 if bits[a] == bits[b] else -1
    assert totals == [
        int(pop[key]["sum_" + k + "_hex"], 16) for k in ("start", "Y", "Z")
    ]
    assert hist[key] == h
    assert votes == [w for _, w in masks]


def histories():
    h, masks, pops = s.distributions()
    for m in s.SHORT:
        k = m, "shell", 0
        assert [q for q, _ in masks[k]] == list(combinations(range(2 * m), 2))
        if m <= 20:
            verify_population(k, range(2**m, 2 ** (m + 1)), h, pops, masks[k])
    for m in s.LONG:
        seed = 250310000 + 10 * m
        gen = stream(seed + 2)
        assert [draw(gen, 2 * m, 2 * (m // 1000)) for _ in range(256)] == [
            q for q, _ in masks[m, "slice", 0]
        ]
        for b in range(2):
            key = m, "slice", b
            gen = stream(seed + b)
            for _ in range(int(pops[key]["proposals"])):
                x = propose(m, gen, m)
                if x is not None and path(m, x) is not None:
                    break
            else:
                raise AssertionError
            assert x == int(pops[key]["first_start_hex"], 16)
        gen = stream(seed + 3)
        for b in range(16):
            key = m, "family", b
            for i in range(int(pops[key]["proposals"])):
                x = propose(m, gen, m - 10)
                assert (x is not None) == (i + 1 == int(pops[key]["proposals"]))
            first = int(pops[key]["first_start_hex"], 16)
            if first:
                assert x <= first < x + 2**m and (first - x) % (1 << (m - 10)) == 0
                assert path(m, first) is not None
            if (b == 0 and m <= 2000) or (m, b) == (3000, 12):
                verify_population(key, range(x, x + 2**m, 1 << (m - 10)), h, pops)
    print(
        "Checked scalar shells 18,20, three entire 1024-lift families, long proposal and selector streams."
    )


def transforms():
    for m in s.SHORT + s.LONG:
        k = s.high_cut(m)
        assert 2 ** (20 * m) < 3 ** (5 * k + 7 * m) and 3 ** (
            5 * k + 7 * m - 5
        ) < 2 ** (20 * m)
    for n in range(4, 25):
        k = s.high_cut(n // 2)
        for d in range(min(k, 9)):
            A, cs = s.hahn(k, d)
            ws = s.parity_weights(n, cs)
            values = []
            for a in range(n + 1):
                val = sum(c * comb(a, r) for r, c in enumerate(cs))
                assert val == sum(
                    w * F(s.coeff(n, i, a), comb(n, i)) for i, w in enumerate(ws)
                )
                if a >= k:
                    assert val >= 1
                values.append(val)
            assert values[k] == 1
            assert sum(v * v for v in values[:k]) == k / ((2 * d + 1) * A)
            for r in range(d):
                assert sum(v * comb(a, r) for a, v in enumerate(values[:k])) == 0
    # All recorded Krawtchouk numerators from the three-term recurrence.
    h, _, _ = s.distributions()
    for row in s.read("scores"):
        n = 2 * int(row["m"])
        num = 0
        for a, v in h[s.key(row)].items():
            old, now = 0, 1
            for i in range(int(row["j"])):
                val, rem = divmod((n - 2 * a) * now - (n - i + 1) * old, i + 1)
                assert not rem
                old, now = now, val
            num += v * now
        assert num == int(row["numerator"])
    print(
        "Checked high cuts, Krawtchouk recurrence, Hahn norms, exterior and sign expansions."
    )


def fair_check():
    # Independently sum the complementary central interval by the three-term recurrence.
    for r in s.read("fair"):
        m, j, g = map(int, (r["m"], r["j"], r["gap"]))
        n = 2 * m
        center = var = 0
        weight = comb(n, m)
        for a in range(m, m + g):
            old, now = 0, 1
            for i in range(j):
                old, now = now, ((n - 2 * a) * now - (n - i + 1) * old) // (i + 1)
            center += weight * (1 + (a != m))
            var += weight * (1 + (a != m)) * now * now
            weight = weight * (n - a) // (a + 1)
        assert abs(1 - F(center, 2**n) - F(r["fair_probability"])) < F("1e-19")
        assert abs(1 - F(var, 2**n * comb(n, j)) - F(r["fair_second_moment"])) < F(
            "1e-19"
        )


def compare(name, rows):
    assert [{k: str(v) for k, v in r.items()} for r in rows] == list(s.read(name))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    cells()
    rates()
    transforms()
    histories()
    scores, stats, tests = s.run()
    compare("scores", scores)
    compare("selector_stats", stats)
    compare("filters", s.filters())
    compare("fair", s.fair_diagnostics())
    fair_check()
    outlier = next(r for r in scores if s.key(r) == (3000, "family", 12))
    drop = s.coeff(6000, 6, 3190)
    total = outlier["numerator"]
    assert total > 0 and (total - drop) ** 2 < 486 * comb(6000, 6) and total < drop
    assert (
        97800**2 * outlier["denominator"]
        < (10000 * total) ** 2
        < 97802**2 * outlier["denominator"]
    )
    print(
        "Outlier Z contributions",
        drop / outlier["denominator"] ** 0.5,
        (total - drop) / (486 * comb(6000, 6)) ** 0.5,
    )
    print("Certified rates and tables. Forecasts", tests)
