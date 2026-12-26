"""Verify overlap counts, mixed-residue exposures and numerical certificates."""

import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import accumulate, product
from math import ceil, comb, exp, fsum, log, log2, prod

from balanced_paths import CASES, POWER, Path
from check_balanced import extended_pressure
from check_height import direct_kernel
from check_history import schedule_bounds
from check_increments import read
from check_shared import DL, DU, PL, PU, SIG, entropy, kl, logs
from compatible_kernel import OPTIONS, group_totals
from compatible_middle import CASES as MIDDLE_CASES
from compatible_middle import calculate
from compatible_paths import candidates, grid_rows, overlap_rows, signed
from height_kernels import GRID, SCALE, lists
from survivor_paths import fibers


def direct():
    m, k, h = 9, 6, 4
    n, radius, size, hits = fibers(m, k, h)
    N = 1 << n
    values = [
        (u if 3 * u <= k * 3**k else u - N, v, w) for u in hits for v, w, *_ in hits[u]
    ]
    assert len(values) == (2 * radius + 1) * size
    return m, k, h, N, values


def check_overlap():
    m, k, h, N, values = direct()
    exact = defaultdict(set)
    for u, v, w in values:
        exact[u].add((v, w))
    paths = {u: Path(m, k, h, u % N) for u in exact}
    assert all(signed(path) == u for u, path in paths.items()) and min(paths) < 0
    # Independent oracle from all shortcut orbits, without a suffix search.
    rectangles = 0
    for t in range(m + 1):
        raw = defaultdict(list)
        groups = defaultdict(dict)
        for u, v, w in values:
            a = (w % (1 << t)).bit_count()
            G = 3 ** (k - a)
            mod = (1 << t) * G
            raw[mod, u % mod].append((u, v, w))
            i = (N // G).bit_length() if G != 1 else N.bit_length() - 1
            assert 2 ** (i - 1) * G < N <= 2**i * G
            if i <= m:
                key = v, (w % (1 << i)) >> t
                x, y = groups[a].setdefault(key, (set(), set()))
                x.add(u % (1 << i))
                y.add(u % G)
        for a, parts in groups.items():
            G = 3 ** (k - a)
            B = 2 ** (N // G).bit_length()
            rect = Counter(xy for x, y in parts.values() for xy in product(x, y))
            true = Counter(
                (u % B, u % G) for u, v, w in values if (w % (1 << t)).bit_count() == a
            )
            assert rect == true
            rectangles += 1
        moduli = {key[0] for key in raw}
        for u, path in paths.items():
            guard, check = candidates(path, t)
            expected = {
                (v, w): (z - u) // P for P in moduli for z, v, w in raw[P, u % P]
            }
            assert check == expected
            assert {key for key, d in check.items() if d % (1 << guard) == 0} == exact[
                u
            ]
    assert rectangles > 0
    print(
        "Verified all cuts on",
        len(exact),
        "signed addresses and",
        rectangles,
        "rectangle counts.",
    )


def check_tree():
    m, _k, _h, N, values = direct()
    histogram = Counter(u for u, v, w in values)
    M = sum(z**9 for z in histogram.values())
    # Compare global moments, the signed child identity and every exit.
    steps = exits = 0
    for i in range(N.bit_length() - 1):
        P = 1 << i
        while P < N:
            for b in [2, 3]:
                cells = defaultdict(Counter)
                for u, v, w in values:
                    cells[u % P][(u // P) % b] += 1
                after = 0
                for counts in cells.values():
                    total = sum(counts.values())
                    delta = sum((b * counts[c] - total) ** 2 for c in range(b))
                    cost = b**8 * sum(z**9 for z in counts.values())
                    gap = (cost - total**9) * b
                    assert 8 * delta * total**7 <= gap <= 10000 * delta * total**7
                    after += cost
                assert P**8 * after <= (b * P) ** 8 * ceil(N / (b * P)) ** 8 * M
                if P * b >= N:
                    assert after == b**8 * M
                    exits += 1
                steps += 1
            P *= 3
    print("Verified", steps, "mixed edges and", exits, "terminal moment identities.")
    # Partition a slot at the root, a different slot after the first digit.
    # Track the weight in Theorem 7 over all paths, including zero gains.
    terminals = Counter()
    zero = []

    def walk(P, slots, factor, depth, partitioned=False):
        if P >= N:
            assert len({u for slot in slots for u, _, _ in slot}) == 1
            z = prod(map(len, slots))
            terminals[P] += z
            return F(P**8 * z, N**9) / factor
        if depth in (0, 1) and not partitioned:
            col = depth
            groups = defaultdict(list)
            for row in slots[col]:
                groups[row[1] % 3 if col == 0 else row[2] >> (m - 2)].append(row)
            return sum(
                walk(P, slots[:col] + [g] + slots[col + 1 :], factor, depth, True)
                for g in groups.values()
            )

        def split(b):
            groups = [[[] for c in range(b)] for slot in slots]
            for j, slot in enumerate(slots):
                for row in slot:
                    groups[j][(row[0] // P) % b].append(row)
            children = [
                list(block) for block in zip(*groups, strict=True) if all(block)
            ]
            gain = F(
                b**8 * sum(prod(map(len, child)) for child in children),
                prod(map(len, slots)),
            )
            return gain, b, children

        gain, b, children = min(split(2), split(3))
        if gain == 0:
            zero.append(P)
            return F(0)
        return sum(walk(b * P, child, factor * gain, depth + 1) for child in children)

    charged = walk(1, [values] * 9, F(1), 0)
    assert charged <= F(len(values), N) ** 9 and sum(terminals.values()) == M
    assert len(terminals) > 1 and zero
    print(
        "Adaptive tree counted", M, "ordered tuples at", len(terminals), "final moduli."
    )


def check_tables():
    assert [calculate(*c) for c in MIDDLE_CASES] == list(read("compatible_middle"))
    overlaps = list(map(tuple, overlap_rows()))
    assert overlaps == list(read("compatible_overlaps"))
    example = [r for r in overlaps if r[:3] == (41, 26, 31) and r[9] == 0]
    assert [r[10:14] for r in example] == [
        (20, 83, 20, 83),
        (18, 44, 17, 10),
        (14, 21, 13, 9),
    ]
    p = Path(*CASES[2])
    first, second, last = [candidates(p, t)[1] for t in (29, 33, 36)]
    assert sorted(d for (v, _), d in first.items() if v == -731) == [12, 13, 14]
    assert all(any(v == -731 for v, _ in row) for row in (second, last))
    (key,) = (first.keys() & second.keys()) - last.keys()
    assert (key[0], first[key], second[key]) == (993, -208, -117)
    scores = [p.balance(s) for s in range(p.m + 1)]
    z = len(p.hits)
    separate = -POWER * log(
        fsum(exp(-min(r[0][v] - r[-1] for r in scores) / POWER) for v in p.hits) / z
    )
    common = min(9 * log(z) - r[3] - r[-1] for r in scores)
    assert common - POWER * log(p.m + 1) <= separate <= common + 1e-10
    rows = list(map(tuple, grid_rows()))
    assert rows == list(read("compatible_grid"))
    assert (
        len(rows) == 170
        and sum(min(x / y, r / s) < 1 for i, j, _, x, y, r, s, *_ in rows) == 22
    )
    assert [r[-1] for r in rows if r[-1]] == [3] * 8 + [2] * 10
    for col, target in [(3, 80.87929), (7, 36.15723)]:
        total = F(1)
        for row in rows:
            if row[-1]:
                idx = col + 2 * (row[-1] - 2)
                total *= F(row[idx], row[idx + 1])
        assert abs(log2(total) - target) < 5e-6
    assert SIG * logs(3)[1] - entropy(SIG, 1) < F(".07")
    assert (1 - DU) * 7 / 8 - F(".02") > F(".02378")
    assert 7 * DL / 8 + 9 * F(".02378") - 1 > F(".0452")
    print("Verified overlap and grid tables, restart comparison and example exponents.")


def check_binary():
    t = F(".5975")
    for r in range(5, 10):
        ((key, rows),) = lists(t, 5, r, 2, 2, first=r)
        assert key == (r, 0)
        exact = direct_kernel(r, t, 0)
        n = 1 << (r - 1)
        for h in range(4):
            for i in (0, 1):
                upper = [
                    F(a[4 + i], GRID) for a in rows if a[2] == h for _ in range(a[3])
                ]
                actual = [
                    abs(exact[y] + (-1) ** i * exact[y + n]) / 2 for y in range(h, n, 4)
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
        for q in (9, 18):
            groups = dict(group_totals(rows, q, r, 2))
            for val, num in groups.items():
                indices = [
                    i
                    for i in range(n)
                    if min(2, (i & -i).bit_length() - 1 if i else 2) == val
                ]
                mean = sorted(
                    ((exact[i] + exact[i + n]) / 2 for i in indices), reverse=True
                )
                contrast = sorted(
                    (abs(exact[i] - exact[i + n]) / 2 for i in indices), reverse=True
                )
                value = sum(
                    (a + b) ** q + (a - b) ** q - 2 * a**q
                    for a, b in zip(mean, contrast, strict=True)
                )
                assert value <= F(num, GRID**q)
    # Force carries across both limbs. On a constant law every true mean is 1.
    ((key, rows),) = lists(F(1, 2), 5, 141, 2, 1, first=141)
    assert key == (141, 0) and max(row[3] for row in rows) > 1 << 128
    for h in range(4):
        assert sum(row[3] for row in rows if row[2] == h) == 1 << 138
    assert all(row[4] == GRID for row in rows)
    # Each sampled depth must be independent of the final stop parameter.
    for (r, i), runs in lists(t, 5, 15, 2, 2, first=5):
        assert i == 0 and list(lists(t, 5, r, 2, 2, first=r)) == [((r, 0), runs)]
    print(
        "Short terminal lists agree with direct bounds. Large ranks preserve exact volume."
    )


def rates(option, rows):
    q, u, seed, depth, bits, width, first = option
    assert bits in (6, 7, 8)
    assert (seed, width, GRID, SCALE) == (20, 64, 1 << 42, 1 << 19)
    t = F(u, 10**5)
    weights = [
        ceil(SCALE * (2 * t) ** j * (2 - 2 * t) ** (seed - j)) for j in range(seed + 1)
    ]
    assert (
        sum(comb(seed, j) * w * w for j, w in enumerate(weights))
        < 998244353 * 3221225473
    )
    for prime in (998244353, 3221225473):
        assert max(weights) < prime and (prime - 1) % (1 << seed) == 0
    assert [tuple(row[:-1]) for row in rows] == [
        (*option, r, val)
        for r in range(first, depth + 1, bits)
        for val in range(bits + 1)
    ]
    assert all(row[-1] > 0 for row in rows)
    a = 2 * (t * t + (1 - t) ** 2)
    factor = (a**q / 2) ** bits
    prev = None
    if q == 18:
        # Lemma 7 of Quotient forecasts, also checked in check_balanced.py.
        assert t == F(".5975") and first == 124 + bits
        prev = F(".026951345")
    result = {}
    for start in range(0, len(rows), bits + 1):
        block = rows[start : start + bits + 1]
        r = block[0][-3]
        values = [F(row[-1], (1 << r) * GRID**q) for row in block]
        tail = values[-1] if prev is None else min(values[-1], factor * prev)
        bound = sum(values[:-1]) + tail
        prev = F(ceil(bound * (1 << 96)), 1 << 96)
        lo, hi = 10**9, 2 * 10**9
        while hi - lo > 1:
            mid = (lo + hi) // 2
            eta = F(mid, 10**9)
            if prev < (eta - 1) * eta ** (r - 1):
                hi = mid
            else:
                lo = mid
        eta = F(hi, 10**9)
        assert prev < (eta - 1) * eta ** (r - 1)
        result[r] = (prev, eta, logs(eta)[1])
    return result


def schedule():
    pressure = extended_pressure()
    pressure[2, 6315000, 87] = F(".00172186")
    lower = [
        [
            601559,
            446103,
            353742,
            296360,
            259616,
            235790,
            219930,
            215142,
            216232,
            222086,
            227870,
            233848,
            240243,
            246374,
            252379,
        ],
        [
            794562,
            589527,
            462112,
            381665,
            329058,
            293385,
            268541,
            250280,
            237919,
            231202,
            230058,
            233848,
            240243,
            246374,
            252379,
        ],
    ]
    for i in (0, 1):
        scores = schedule_bounds(i, pressure, "compatible_orders")
        assert all(x > F(c, 100000) for x, c in zip(scores, lower[i], strict=True))
        print(
            "Worst schedule, coefficient",
            5 + scores.index(min(scores)),
            float(8 - min(scores)),
        )
        assert min(scores) > F(["2.1514220", "2.3005812"][i])
        if i:
            assert 1 + (7 - F("2.3005812")) * (1 - DL) < F("1.23518")


def price(rate):
    q = 18
    t = F(".5975")
    lam = F(".6308")
    assert F(1, 2) < t < lam < PL
    ex = rate + 2 * q * kl(PU, t)
    er = 2 * q * kl(PU, lam)
    slope = (q - 1) * F("1.000639") / 2 - ex + er
    assert slope > 0
    rank = 1 + q * (2 * DU - 1) + ex + slope * (SIG * logs(3)[1] - 1)
    R = F(ceil(rank * 10**6), 10**6)
    group = ((32 - q) * (95 * F(".933592") + 4 * DU / 3) + 64 * R) / (96 - q)
    G = F(ceil(group * 10**6), 10**6)
    return R, G, F(ceil(3 * G * 10**5 / 2), 10**5)


def check_rates():
    assert OPTIONS == [
        (9, 63150, 20, 165, 6, 64, 21),
        (18, 59750, 20, 190, 6, 64, 130),
    ]
    table = list(read("compatible_kernel"))
    assert len(table) == 252
    for option, r, cut, eta, rate in [
        (OPTIONS[0], 87, ".001323294", "1.001194209", ".00172186"),
        (OPTIONS[1], 190, ".0138183545", "1.005192340", ".00747159"),
    ]:
        values = rates(option, [row for row in table if row[0] == option[0]])
        b, y, upper = values[r]
        assert b < F(cut) < (y - 1) * y ** (r - 1)
        assert y == F(eta) and upper < F(rate)
        assert upper == min(v[2] for v in values.values())
        print("Order, depth, certificate, rate", option[0], r, float(b), float(upper))
    bounds = price(F(".00747159"))
    assert bounds == tuple(map(F, ["17.395058", "30.419149", "45.62873"]))
    print("Rank, grouping and price upper bounds", *[float(x) for x in bounds])


if __name__ == "__main__":
    check_overlap()
    check_tree()
    check_tables()
    check_rates()
    schedule()
    if "--binaries" in sys.argv:
        check_binary()
