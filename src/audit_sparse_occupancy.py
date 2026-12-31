"""Check shell data by independent residue enumeration and threshold comparisons."""

import subprocess
from collections import defaultdict
from itertools import combinations
from math import prod
from pathlib import Path

from four_block import future_threshold, threshold
from four_block import parse as parse_four
from sparse_occupancy import FIELDS, ROOT, parse


def reduced(g):
    for d in (2, 3):
        while g % d == 0:
            g //= d
    return g


def direct(m):
    t = 3 * m // 4
    n = 2 * m
    L = 1 << (m - t)
    k = future_threshold(m)
    end = next(i for i in range(4 * m + 1) if i * 1584962 >= 3781051 * m)
    assert (end - 1) * 1584963 < 3781051 * m
    need = [threshold(i) for i in range(n + 1)]
    floors = [
        max(
            0,
            next(
                z
                for z in range(i + 1)
                if (3 ** (50 * z)) * (2 ** (37 * m)) >= 2 ** (50 * i)
            ),
        )
        for i in range(4 * m + 1)
    ]
    minimum = next(z for z in range(1, L + 1) if z**40 >= 2 ** (3 * m))
    density = [next(z for z in range(i + 1) if z**1000 >= i**989) for i in range(L + 1)]
    # All possible intervals, including empty endpoints.
    spans = [[] for _ in range(L + 1)]
    for s in range(1, L):
        if reduced(s) != 1:
            continue
        for a in range(L):
            bits = 0
            for j, b in enumerate(range(a, L, s), 1):
                bits |= 1 << b
                if j >= minimum:
                    spans[density[j]].append(bits)
    hist = {(i, j): [0, 0, 0] for i in range(2) for j in range(3)}
    totals = dict.fromkeys(FIELDS, 0)
    totals["m"] = m
    for res in range(1 << t):
        x = res
        w = 0
        for j in range(1, t + 1):
            w += x % 2
            x = (3 * x + 1) // 2 if x % 2 else x // 2
            if w < need[j]:
                break
        else:
            totals["prefixes"] += 1
            rows = {}
            mask = 0
            for a in range(L):
                # Recompute the full positive integer at this lift.
                x = (1 << m) + res + (a << t)
                W = 0
                for j in range(1, n + 1):
                    W += x % 2
                    x = (3 * x + 1) // 2 if x % 2 else x // 2
                    if W < need[j]:
                        break
                else:
                    if 5 * W >= 7 * m:
                        continue
                    totals["N"] += 1
                    totals["sumY"] += x
                    word = []
                    ok = True
                    for j in range(n + 1, 2 * n + 1):
                        word.append(x % 2)
                        x = (3 * x + 1) // 2 if x % 2 else x // 2
                        ok &= W + sum(word) >= floors[j]
                    totals["sumZ"] += x
                    ok &= W + sum(word) >= end
                    high = sum(word) >= k
                    totals["B"] += high
                    seg = n // 4
                    weights = tuple(sum(word[i : i + seg]) for i in range(0, n, seg))
                    rows[a] = (W, weights, word[::seg], ok, high)
                    mask |= 1 << a
            blocked = 0
            for h in range(minimum, len(rows) + 1):
                for span in spans[h]:
                    if (mask & span).bit_count() >= h:
                        blocked |= span
            grouped = defaultdict(list)
            for a, (W, wts, first, ok, high) in rows.items():
                if blocked >> a & 1:
                    continue
                totals["sparse"] += 1
                totals["sparse_high"] += high
                if not ok:
                    continue
                totals["sparse_band"] += 1
                totals["sparse_band_high"] += high
                grouped[W, wts, high].append((a, first))
            for (_, wts, high), items in grouped.items():
                for (a, f), (b, h) in combinations(items, 2):
                    for j, g in enumerate((None, b - a, reduced(b - a))):
                        if g is not None and g**100 <= len(rows) ** 101:
                            continue
                        counts = hist[int(high), j]
                        counts[0] += 1
                        counts[1] += int(f == h)
                        counts[2] += prod(x * x + (seg - x) ** 2 for x in wts)
    assert (totals, {k: tuple(v) for k, v in hist.items()}) == parse(
        (ROOT / f"{m}.txt").read_text()
    )
    print(m, "independent progression and pair reconstruction passed", flush=True)


def full_check():
    # Using the older binary prefix recursion through m instead of 3m/4.
    # The 36-step first word fits in unsigned long long. 4m steps fit in 128 bits.
    source = Path("src/four_block.cpp").read_text()
    assert "limit = 34" in source and "for (m = 8; m <= top" in source
    path = ROOT / "cross-check.cpp"
    path.write_text(
        source.replace("limit = 34", "limit = 36").replace(
            "for (m = 8; m <= top", "for (m = 36; m <= top"
        )
    )
    subprocess.run(
        ["g++", "-O3", "-std=c++17", str(path), "-o", str(ROOT / "cross-check")],
        check=True,
    )
    data = (
        [36]
        + [threshold(i) for i in range(1, 145)]
        + [future_threshold(i) for i in range(1, 37)]
    )
    raw = subprocess.run(
        [ROOT / "cross-check"],
        input=" ".join(map(str, data)),
        text=True,
        capture_output=True,
        check=True,
    ).stdout
    confirm36(raw)


def confirm36(raw):
    s = parse_four(raw)[0][36]
    p, _ = parse((ROOT / "36.txt").read_text())
    assert [
        sum(val[i] for k, val in s.items() if 0 < 5 * k < 7 * 36) for i in (0, 3)
    ] == [p["N"], p["B"]]
    print(36, "older full first-word recursion confirms N, B", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for m in [16, 20, 24]:
        direct(m)
    full_check()
