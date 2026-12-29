"""Reproduce the exact parity-agreement histogram with both terminal integers."""

import argparse
import csv
import subprocess
from fractions import Fraction as F
from math import comb
from pathlib import Path

from four_block import future_threshold, threshold

ROOT = Path(__file__).resolve().parents[1]


def inputs(top):
    yield top
    for m in range(8, top + 1):
        yield future_threshold(m)
        for j in range(1, 2 * m + 1):
            yield threshold(j)
            # s_(2m+j) >= -37m/50, with no comparison of floating-point logs.
            yield next(
                w
                for w in range(4 * m + 1)
                if 3 ** (50 * w) >= 2 ** (50 * (2 * m + j) - 37 * m)
            )


def run(top):
    raw = subprocess.run(
        [ROOT / "build/continuation_pairs"],
        input=" ".join(map(str, inputs(top))) + "\n",
        text=True,
        capture_output=True,
        check=True,
    )
    return raw.stdout


def decimal(value):
    return f"{float(value):.12f}"


def summarize(m, counts, hist, shorter):
    n, heavy, deep, deep_heavy, late = counts
    steps = 27 * m // 20
    assert sum(x + y for x, y in shorter) == late**2
    late_mid = sum(
        41**j * 39 ** (steps - j) * x
        for j, (x, _) in enumerate(shorter)
        if 513 * steps < 1000 * j < 915 * steps
    )
    size = n - deep
    length = 2 * m
    assert sum(x + y for x, y in hist) == size**2
    # Common integer denominator 40^length. The middle band is normalized
    # by |S|^2, the mean energy by the square of the retained population.
    total = mid = merged = close = 0
    for a, (x, y) in enumerate(hist):
        weight = 41**a * 39 ** (length - a)
        total += (x + y) * weight
        merged += y
        if 513 * length < 1000 * a < 915 * length:
            mid += x * weight
        if 1000 * a >= 915 * length:
            close += x
    assert total >= size**2 * 40**length
    fair = F(
        sum(comb(length, k) for k in range(future_threshold(m), length + 1)), 2**length
    )
    energy = F(total, size**2 * 40**length)
    return [
        m,
        n,
        heavy,
        deep,
        deep_heavy,
        size,
        size**2,
        merged,
        close,
        decimal(F(heavy, n)),
        decimal(fair),
        decimal(energy),
        decimal(F(mid, n**2 * 40**length)),
        late,
        decimal(F(late_mid, n**2 * 40**steps)),
    ]


def write(text, top, out):
    rows = iter(text.splitlines())
    out.mkdir(parents=True, exist_ok=True)
    with (
        (out / "continuation_pairs.csv").open("w", newline="") as fp,
        (out / "continuation_late.csv").open("w", newline="") as fl,
        (out / "continuation_totals.csv").open("w", newline="") as ft,
    ):
        pairs = csv.writer(fp, lineterminator="\n")
        late_pairs = csv.writer(fl, lineterminator="\n")
        late_pairs.writerow(
            ["m", "steps", "agreements", "distinct_at_cut", "same_at_cut"]
        )
        shells = csv.writer(ft, lineterminator="\n")
        pairs.writerow(["m", "agreements", "distinct_terminal", "same_terminal"])
        shells.writerow(
            [
                "m",
                "eligible",
                "heavy",
                "deep",
                "deep_heavy",
                "retained",
                "ordered_pairs",
                "merged",
                "near_perfect_distinct",
                "observed_rate",
                "fair_rate",
                "energy_per_retained_pair",
                "middle_per_eligible_pair",
                "late",
                "late_middle_per_eligible_pair",
            ]
        )
        for m in range(8, top + 1):
            r, key, *counts = map(int, next(rows).split())
            assert (r, key) == (m, -1)
            hist = []
            for j in range(2 * m + 1):
                r, a, x, y = map(int, next(rows).split())
                assert (r, a) == (m, j)
                hist.append((x, y))
                pairs.writerow((m, a, x, y))
            shorter = []
            steps = 27 * m // 20
            for j in range(steps + 1):
                r, a, x, y = map(int, next(rows).split())
                assert (r, a) == (m, j)
                shorter.append((x, y))
                late_pairs.writerow((m, steps, a, x, y))
            shells.writerow(summarize(m, counts, hist, shorter))
        assert next(rows, None) is None
    print(f"Wrote exact pair counts and summary statistics through m={top}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-m", type=int, default=28, choices=range(8, 29))
    parser.add_argument("--out", type=Path, default=ROOT / "build")
    args = parser.parse_args()
    write(run(args.max_m), args.max_m, args.out)
