"""Count four-block survivors, testing the final weight after every prefix failure.

Build with make build/four_block before running this driver. Numerical ratios
are for display. Integer comparisons select every word, start and threshold.
"""

from __future__ import annotations

import argparse
import csv
import math
import subprocess
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def threshold(t):
    """Smallest r with 3^r >= 2^t."""
    r = 0
    while 3**r < 1 << t:
        r += 1
    return r


def future_threshold(m):
    """Smallest r >= (4/log2(3)-7/5)m, independent of initial surplus."""
    r = 0
    while 3 ** (5 * r + 7 * m) < 1 << (20 * m):
        r += 1
    return r


def continuations(length, offset=0, weight=0):
    """Count all binary suffixes keeping every prefix above the barrier."""
    states = {weight: 1}
    for j in range(1, length + 1):
        minimum = threshold(offset + j)
        states = {
            r: states.get(r, 0) + states.get(r - 1, 0)
            for r in range(minimum, weight + j + 1)
        }
    return sum(states.values())


def reference(m):
    """Independent check by direct enumeration of every start in small shells."""
    counts = defaultdict(Counter)
    cutoff = future_threshold(m)
    for n in range(1 << m, 2 << m):
        x, k, reached, weight = n, 0, 0, None
        for t in range(1, 4 * m + 1):
            k += x % 2
            x = (3 * x + 1) // 2 if x % 2 else x // 2
            if reached == t - 1 and 3**k >= 1 << t:
                reached = t
            if t == 2 * m:
                weight = k
        if reached >= m:
            counts[0][0] += 1
        if reached >= 2 * m:
            for index, flag in enumerate(
                (True, reached >= 3 * m, reached >= 4 * m, k - weight >= cutoff)
            ):
                counts[weight][index] += int(flag)
    return {r: tuple(row[i] for i in range(4)) for r, row in counts.items()}


def enumerate_shells(top):
    limits = [top] + [threshold(j) for j in range(1, 4 * top + 1)]
    limits += [future_threshold(m) for m in range(1, top + 1)]
    text = subprocess.run(
        [ROOT / "build/four_block"],
        input=" ".join(map(str, limits)) + "\n",
        text=True,
        capture_output=True,
        check=True,
    ).stdout
    return parse(text)


def parse(text):
    results, steps = defaultdict(dict), defaultdict(dict)
    for line in text.splitlines():
        m, r, *row = map(int, line.split())
        if r < 0:
            j = -r - 1
            assert len(row) == 2 * (j + 1) and j not in steps[m]
            steps[m][j] = list(zip(row[::2], row[1::2]))
            continue
        assert len(row) == 4 and r not in results[m]
        results[m][r] = tuple(row)
    return results, steps


def decimal(x):
    return f"{float(x):.9f}"


def compare(results, out):
    with (ROOT / "data/window_counts.csv").open() as f:
        prev = {
            int(r["m"]): (int(r["one_block"]), int(r["two_blocks"]))
            for r in csv.DictReader(f)
        }
    out.mkdir(parents=True, exist_ok=True)
    with (
        (out / "four_block_shells.csv").open("w", newline="") as sf,
        (out / "four_block_groups.csv").open("w", newline="") as gf,
    ):
        table, groups = (
            csv.writer(sf, lineterminator="\n"),
            csv.writer(gf, lineterminator="\n"),
        )
        table.writerow(
            [
                "m",
                "H1",
                "H2",
                "H3",
                "E3",
                "ratio3",
                "H4",
                "E4",
                "ratio4",
                "low2",
                "low4",
                "predicted_low4",
                "high2",
                "high4",
                "future_threshold",
                "low_heavy",
                "heavy_rate",
                "fair_heavy_rate",
            ]
        )
        groups.writerow(
            [
                "m",
                "W2m",
                "H2",
                "H3",
                "H4",
                "low_or_high",
                "actual_rate4",
                "fair_rate4",
                "heavy",
            ]
        )
        for m, data in sorted(results.items()):
            if m <= 15:
                assert reference(m) == data
            H1 = data[0][0]
            assert H1 == continuations(m)
            H2 = H3 = H4 = low2 = low4 = heavy = pred = 0
            cut = future_threshold(m)
            den = 1 << (2 * m)
            for k, (a, b, c, d) in sorted(data.items()):
                if k == 0:
                    continue
                assert 0 <= c <= b <= a and 0 <= d <= a
                H2 += a
                H3 += b
                H4 += c
                low = 5 * k < 7 * m
                allowed = continuations(2 * m, 2 * m, k)
                if low:
                    low2 += a
                    low4 += c
                    heavy += d
                    pred += a * allowed
                    assert c <= d
                groups.writerow(
                    [
                        m,
                        k,
                        a,
                        b,
                        c,
                        "low" if low else "high",
                        decimal(Fraction(c, a)),
                        decimal(Fraction(allowed, den)),
                        d,
                    ]
                )
            assert (H1, H2) == prev[m]
            E3 = Fraction(continuations(3 * m), 1 << (2 * m))
            E4 = Fraction(continuations(4 * m), 1 << (3 * m))
            tail = sum(math.comb(2 * m, j) for j in range(cut, 2 * m + 1))
            table.writerow(
                [
                    m,
                    H1,
                    H2,
                    H3,
                    decimal(E3),
                    decimal(H3 / E3),
                    H4,
                    decimal(E4),
                    decimal(H4 / E4),
                    low2,
                    low4,
                    decimal(Fraction(pred, den)),
                    H2 - low2,
                    H4 - low4,
                    cut,
                    heavy,
                    decimal(Fraction(heavy, low2)) if low2 else "",
                    decimal(Fraction(tail, den)),
                ]
            )
    print(
        f"Checked m=8..{max(results)}, including direct scans through m={min(max(results), 15)}."
    )
    print("All first and second block counts agree with data/window_counts.csv.")


def binomial(n, k):
    return math.comb(n, k) if 0 <= k <= n else 0


def predict(totals, steps, out):
    """Store K_j times 2^(2m-j), along with the exact signed increment."""
    with (out / "four_block_steps.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            [
                "m",
                "j",
                "eligible",
                "assigned_ones",
                "score_numerator",
                "signed_numerator",
            ]
        )
        for m, table in sorted(steps.items()):
            count, target = (
                sum(row[k] for r, row in totals[m].items() if r and 5 * r < 7 * m)
                for k in (0, 3)
            )
            cutoff = future_threshold(m)
            hist = [count]
            score = count * sum(binomial(2 * m, k) for k in range(cutoff, 2 * m + 1))
            assert sorted(table) == list(range(2 * m))
            for j, pairs in sorted(table.items()):
                assert hist == [sum(pair) for pair in pairs]
                left = 2 * m - j
                delta = sum(
                    (y - x) * binomial(left - 1, cutoff - 1 - a)
                    for a, (x, y) in enumerate(pairs)
                )
                writer.writerow([m, j, count, sum(y for x, y in pairs), score, delta])
                hist = [x for x, y in pairs] + [0]
                for a, (x, y) in enumerate(pairs):
                    hist[a + 1] += y
                assert (score + delta) % 2 == 0
                score = (score + delta) // 2
                # Recount the remaining fair continuations without using delta.
                tails = [0] * (left + 1)
                for k in reversed(range(left)):
                    tails[k] = tails[k + 1] + binomial(left - 1, k)
                assert score == sum(
                    v * tails[min(left, max(0, cutoff - a))] for a, v in enumerate(hist)
                )
            assert score == target == sum(hist[cutoff:])
        print("Verified the signed increments at every cut.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--max-m", type=int, default=34, choices=range(8, 35))
    cli.add_argument("--out", type=Path, default=ROOT / "build")
    args = cli.parse_args()
    totals, steps = enumerate_shells(args.max_m)
    assert set(totals) == set(range(8, args.max_m + 1))
    compare(totals, args.out)
    predict(totals, steps, args.out)
