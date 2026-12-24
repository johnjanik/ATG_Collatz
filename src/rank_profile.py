"""Compute normalized rank inputs using only integer operations."""

import argparse
import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def calc(m, k, j):
    proc = subprocess.run(
        [ROOT / "build/rank_prefix", str(m), str(k), str(j)],
        check=True,
        stdout=subprocess.PIPE,
        text=True,
    )
    lines = iter(proc.stdout.splitlines())
    starts, nx, ny = map(int, next(lines).split())
    levels = []
    for i in range(j, -1, -1):
        depth, one, size, total = map(int, next(lines).split())
        h = dict(tuple(map(int, next(lines).split())) for _ in range(size))
        if (
            depth != i
            or len(h) != size
            or one not in h
            or sum(h.values()) != 1 << i
            or total != nx * ny
            or sum(x * n for x, n in h.items()) != total
        ):
            raise ValueError("prefix outputs or total mismatch")
        mass = sum(n * x**32 for x, n in h.items())
        levels.append((m, k, starts, nx, ny, i, min(h), max(h), one, mass))
    if next(lines, None) is not None:
        raise ValueError("extra data")
    return levels[::-1]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full",
        action="store_true",
        help="Compute the m=30 profile through j=30 (over 4 GiB RAM).",
    )
    args = parser.parse_args()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "m",
            "k",
            "starts",
            "X",
            "Y",
            "j",
            "min_count",
            "max_count",
            "address_one_count",
            "sum_32",
        ]
    )
    for params in [(10, 7, 10), (19, 12, 19), (30, 19, 30 if args.full else 22)]:
        out.writerows(calc(*params))
