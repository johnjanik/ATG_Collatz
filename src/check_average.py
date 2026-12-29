"""Independent integer replay of the depth windows and exact gap identities."""

import csv
from collections import defaultdict
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
H, U, V = 30_000_000_000, 10**32, 10**44


def load(name):
    with (ROOT / "data" / (name + ".csv")).open() as f:
        rows = csv.reader(f)
        next(rows)
        return [tuple(map(int, row)) for row in rows]


def thresholds():
    # Shift the certified enclosures of check_suffix.parameters() by 1/40.
    intervals = [("1.4620109", "1.4620119"), ("1.5661555", "1.5661567")]
    bounds = {}
    for d in range(1, 513):
        for a, b in intervals:
            assert int(F(a) * d) == int(F(b) * d)
        lo, hi = int(F(intervals[0][0]) * d) + 1, int(F(intervals[1][0]) * d)
        assert (
            lo == (146201139 * d + 99999999) // 100000000
            and hi == 156615621 * d // 100000000
        )
        bounds[d] = (lo, hi)
    return bounds


def delays():
    best = {}
    for q in range(1, 101):
        numerator = 3**q
        best[q] = F(numerator, 1 << (numerator.bit_length() - 1))
    for end, q, rounded in [
        (1, 1, 3000),
        (6, 2, 9000),
        (11, 7, 15734),
        (52, 12, 74296),
        (100, 53, 479397),
    ]:
        assert min(range(1, end + 1), key=best.get) == q
        assert round(1000 * best[q] / (best[q] - 1)) == rounded
    print("Verified the delay constants by integer comparisons through 100 odd steps.")


def replay():
    origins = [x for (x,) in load("average_origins")]
    assert len(origins) == 64285 and origins == sorted(set(origins))
    intervals = thresholds()
    table = defaultdict(dict)
    closed = defaultdict(int)
    for x in origins:
        assert x % 2 and 1 <= x <= 10**11
        y = x
        s = maximum = 0
        power = 1
        for d in range(1, 513):
            y = 3 * y + 1
            while y % 2 == 0:
                y //= 2
                s += 1
            power *= 3
            # 3**d times the running maximum of the reciprocal gain.
            maximum = max(maximum * 3, 1 << s)
            if maximum > power:
                assert d > 150
                break
            if d < 150:
                continue
            assert y < power
            if 14870110 * d <= 10000000 * s <= 15411556 * d:
                closed[d, s] += 1
            lo, hi = intervals[d]
            b = y << s
            if not (lo <= s <= hi and b > H * power):
                continue
            right = 3 * H * maximum
            left = 3 * H * power
            clipped = max(0, min(2 * b, left) - max(right, b))
            table[d][x] = (U * H * power // b, V * clipped // b, right < 2 * b <= left)
        else:
            raise AssertionError("survived depth 512")
    assert closed == {(d, s): n for d, s, n, x, y in load("suffix_scan") if d >= 150}
    assert max(table) == 320
    return table


def steps(x, count):
    for _ in range(count):
        yield x
        x = 3 * x + 1
        while x % 2 == 0:
            x //= 2


def verify_windows(table):
    windows = load("average_windows")
    assert [r[0] for r in windows] == list(range(150, 322))
    for m, n, v, raw, k, common, na, x, r, lost in windows:
        assert n == m // 40
        block = [table[d] for d in range(m, m + n)]
        all_x = set.intersection(*(set(col) for col in block))
        assert v == sum(map(len, block)) and k == len(all_x)
        assert raw == sum(t[0] for col in block for t in col.values()) // n
        assert common == sum(col[u][0] for col in block for u in all_x) // n
        persistent = {u: sum(col[u][1] for col in block) for u in all_x}
        anchors = [u for u in all_x if all(col[u][2] for col in block)]
        assert len(anchors) == na
        if not na:
            assert (x, r, lost) == (0, 0, U)
            continue
        assert x in anchors
        bounds = []
        for u in anchors:
            offsets = [persistent.get(t, 0) for t in steps(u, m + 1)]
            weight = sum(offsets)
            if u == x:
                assert sum(q > 0 for q in offsets) == r
                winner = weight
            else:
                bounds.append(weight + n * (m + 1))
        # At most n*(m+1) roundings, each smaller than 1/V.
        assert all(t < winner for t in bounds)
        assert lost <= U * (V * n - winner) // (n * V) <= lost + 1
        assert U * (V * n - winner - n * (m + 1)) // (n * V) >= lost - 1
    assert min(windows, key=lambda t: t[-1])[-3:] == (43006996479, 2, 316194478370362)
    assert max(m for m, n, v, t, *_ in windows if t > 2 * U) == 286
    assert max(row[0] for row in windows if row[5] > 2 * U) == 283
    assert max(row[0] for row in windows if row[6]) == 277
    print(
        "Verified the original and persistent weights and every maximizing anchor in 172 windows."
    )


def example(x, h, m, idx, return_time, expected):
    # All offsets refer to the supplied seed. A chain starts at its first offset.
    y = x
    n = m // 40
    states = [x]
    clock = [0]
    while y != 1:
        y = 3 * y + 1
        v = 0
        while y % 2 == 0:
            v += 1
            y //= 2
        states.append(y)
        clock.append(clock[-1] + v)
        assert clock[-1] <= return_time
    assert clock[-1] == return_time
    P = [F(3**i, 2**s) for i, s in enumerate(clock)]
    psi = [p / y for p, y in zip(P, states)]
    assert all(psi[i] > psi[i + 1] for i in range(len(psi) - 1))
    gap = raw = F(0)
    h1 = F(3 * h, 2)
    bounds = thresholds()
    for d in range(m, m + n):
        endpoints = []
        for i in idx:
            k = min(range(i + 1, i + d + 1), key=lambda t: P[t])
            s = clock[i + d] - clock[i]
            lo, hi = bounds[d]
            assert lo <= s <= hi and P[k] > P[i] and states[i + d] < 3**d
            b, e = P[i] / psi[i + d], P[k] / psi[i + d]
            assert h < b < 3 * h and e > h1
            raw += h / b
            endpoints.append((b, e, k))
        assert endpoints[0][0] <= h1 and endpoints[-1][1] >= 3 * h
        deficit = 1 - sum(
            3 * h * (1 / max(b, h1) - F(1) / min(e, 3 * h)) for b, e, _ in endpoints
        )
        assert 0 < deficit < 1
        for j in range(len(idx) - 1):
            assert endpoints[j][2] == idx[j + 1]
            assert endpoints[j][1] < endpoints[j + 1][0]
        assert deficit >= F(1, 3 * states[d + idx[0]])
        gap += deficit
    # The interior depths cancel in the sum of all the gaps.
    boundary = sum(
        3 * h / P[j] * sum(psi[m + t] - psi[m + n + t] for t in range(i, j))
        for i, j in pairwise(idx)
    )
    assert gap == boundary
    assert F(expected[0]) < gap / n < F(expected[1])
    print(
        f"{x}, M={m}, {len(idx)} offsets, mean H times raw weight {float(raw / n):.12f}, exact gap {float(gap / n):.12g} (shown rounded)."
    )


if __name__ == "__main__":
    delays()
    verify_windows(replay())
    example(43006996479, H, 188, [0, 1], 603, ("3.16194e-18", "3.16195e-18"))
    example(
        83987887551,
        300_000_000_000,
        254,
        [4, 6, 7, 28],
        737,
        ("1.36064e-14", "1.36065e-14"),
    )
