"""Full small shells and reproducible samples of the eligible integer starts.

A random rank is uniform on surviving length-m words. Set the high shell
bit, continue exactly, then reject on the remaining eligibility tests.
Use distinct draw indices for the sample estimator, including any repeats.
"""

import argparse
import csv
import hashlib
import random
import subprocess
from bisect import bisect_right
from contextlib import ExitStack
from pathlib import Path

from four_block import future_threshold, threshold

ROOT = Path(__file__).resolve().parents[1]
DRAW = 4096
SHELLS = (10, 12, 14, 16, 18, 20, 21, 22)
SAMPLES = (40, 60, 80, 100, 120, 126)
FILES = {
    "shells": "m mode trials eligible retained heavy retained_heavy b digest",
    "runs": "m k hits all_pairs same_terminal heavy_pairs heavy_same_terminal",
    "splits": "m k start fixed all_pairs same_terminal",
}


def limits(m):
    a = [threshold(j) for j in range(2 * m + 1)]
    f = [0] + [
        next(
            w
            for w in range(4 * m + 1)
            if 3 ** (50 * w) >= 2 ** (50 * (2 * m + j) - 37 * m)
        )
        for j in range(1, 2 * m + 1)
    ]
    return a, f


def unranker(m, a):
    # Suffix counts, followed by a small lookup tree in lexicographic
    # order. Each branch stores an affine parity offset and its weight.
    dp = [[0] * (m + 2) for _ in range(m + 1)]
    for w in range(a[m], m + 1):
        dp[m][w] = 1
    for t in reversed(range(m)):
        for w in range(a[t], t + 1):
            dp[t][w] = dp[t + 1][w] + dp[t + 1][w + 1]
    table = {}
    for t in range(0, m, 7):
        end = min(t + 7, m)
        for w in range(a[t], t + 1):
            options = [(w, 0)]
            for i in range(t, end):
                options = [
                    (v + d, 3 * c + (1 << i) if d else c)
                    for v, c in options
                    for d in (0, 1)
                    if v + d >= a[i + 1]
                ]
            sums = []
            entries = []
            total = 0
            for v, c in options:
                entries.append((total, v, 3 ** (v - w), c))
                total += dp[end][v]
                sums.append(total)
            assert total == dp[t][w]
            table[t, w] = (sums, entries)
    Q = 1 << m
    inv = [pow(3, -w, Q) for w in range(m + 1)]

    def at(k):
        c = w = 0
        for t in range(0, m, 7):
            sums, entries = table[t, w]
            offset, w, f, x = entries[bisect_right(sums, k)]
            k -= offset
            c = f * c + x
        n = Q + ((-c * inv[w]) & (Q - 1))
        y = 3**w * n + c
        assert not y & (Q - 1)
        return n, w, y >> m

    return dp[0][0], at


def shell(m, draw):
    a, f = limits(m)
    total, at = unranker(m, a)
    rng = random.Random(370000 + m)
    rows = []
    digest = hashlib.sha256()
    trials = eligible = heavy = kept_heavy = 0
    k = future_threshold(m)
    while eligible < draw if draw else trials < total:
        n, w, y = at(rng.randrange(total) if draw else trials)
        trials += 1
        for i in range(m + 1, 2 * m + 1):
            odd = y & 1
            w += odd
            if w < a[i]:
                break
            y = (3 * y + 1) >> 1 if odd else y >> 1
        else:
            if 5 * w >= 7 * m:
                continue
            eligible += 1
            Y = y
            low = high = u = 0
            keep = True
            for i in range(2 * m):
                d = y & 1
                u += d
                if i % 2:
                    high |= d << (i // 2)
                else:
                    low |= d << (i // 2)
                y = (3 * y + 1) >> 1 if d else y >> 1
                keep &= w + u >= f[i + 1]
            heavy += u >= k
            if keep:
                rows.append((low, high, y, int(u >= k)))
                kept_heavy += u >= k
            digest.update(f"{n} {Y} {y} {int(keep)}\n".encode())
    return (
        m,
        "sample" if draw else "full",
        trials,
        eligible,
        len(rows),
        heavy,
        kept_heavy,
        (m + 19) // 20,
        digest.hexdigest(),
    ), rows


def count(m, draw, rows, k):
    codes = {v: i for i, v in enumerate(sorted({x[2] for x in rows}))}
    lines = [f"{m} {k} {int(bool(draw))} {len(rows)}"]
    for lo, hi, end, p in rows:
        lines.append(
            f"{lo >> 64} {lo % (1 << 64)} {hi >> 64} {hi % (1 << 64)} {codes[end]} {p}"
        )
    data = subprocess.run(
        [ROOT / "build/scatter"],
        input="\n".join(lines) + "\n",
        text=True,
        capture_output=True,
        check=True,
    )
    for line in data.stdout.splitlines():
        tag, *values = line.split()
        yield "runs" if tag == "H" else "splits", (m, k, *map(int, values))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=ROOT / "build")
    parser.add_argument("--max-m", type=int, default=126)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    with ExitStack() as stack:
        out = {}
        for key, fields in FILES.items():
            file = stack.enter_context(
                (args.out / f"scatter_{key}.csv").open("w", newline="")
            )
            out[key] = csv.writer(file, lineterminator="\n")
            out[key].writerow(fields.split())
        for m in SHELLS + SAMPLES:
            if m > args.max_m:
                break
            draw = DRAW if m in SAMPLES else 0
            stats, rows = shell(m, draw)
            out["shells"].writerow(stats)
            print(*stats[:-1], flush=True)
            for k in [stats[-2]] if draw else [stats[-2], 4, 6]:
                for key, data in count(m, draw, rows, k):
                    out[key].writerow(data)


if __name__ == "__main__":
    main()
