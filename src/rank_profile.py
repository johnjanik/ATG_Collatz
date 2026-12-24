"""Compute normalized rank inputs using only integer operations."""

import argparse
import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def unsigned_masses(m, k):
    """Sum the unsigned completion differences over the viable prefixes."""

    def allowed(j, w):
        return 3 ** (k + w) >= 1 << (m + j)

    ways = [[int(allowed(i, w)) for w in range(i + 1)] for i in range(m + 1)]
    for i in reversed(range(m)):
        for w in range(i + 1):
            ways[i][w] *= ways[i + 1][w] + ways[i + 1][w + 1]
    freq = [1]
    masses = []
    for i in range(m):
        masses.append(
            sum(n * (ways[i + 1][w + 1] - ways[i + 1][w]) for w, n in enumerate(freq))
        )
        prev = [0] + freq + [0]
        freq = [(prev[w] + prev[w + 1]) * allowed(i + 1, w) for w in range(i + 2)]
    return masses


def calc(m, k, j, signed=None):
    proc = subprocess.run(
        [ROOT / "build/rank_prefix", str(m), str(k), str(j)],
        check=True,
        stdout=subprocess.PIPE,
        text=True,
    )
    lines = iter(proc.stdout.splitlines())
    starts, nx, ny = map(int, next(lines).split())
    levels = []
    diffs = []
    unsigned = unsigned_masses(m, k)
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
        if i:
            addr, nd = map(int, next(lines).split())
            delta = dict(tuple(map(int, next(lines).split())) for _ in range(nd))
            if (
                len(delta) != nd
                or addr not in delta
                or sum(delta.values()) != 1 << (i - 1)
            ):
                raise ValueError("difference histogram mismatch")
            diffs.append(
                (
                    m,
                    k,
                    i - 1,
                    min(delta),
                    max(delta),
                    addr,
                    nx * unsigned[i - 1],
                    sum(n * abs(x) for x, n in delta.items()),
                    sum(n * x**2 for x, n in delta.items()),
                    sum(n * x**32 for x, n in delta.items()),
                )
            )
    if signed is not None:
        signed.extend(reversed(diffs))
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
    parser.add_argument(
        "--signed", type=Path, help="Write the signed imbalance profile to this CSV."
    )
    args = parser.parse_args()
    signed = []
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
        out.writerows(calc(*params, signed=signed))
    if args.signed:
        with args.signed.open("w", newline="") as f:
            sign_out = csv.writer(f, lineterminator="\n")
            sign_out.writerow(
                [
                    "m",
                    "k",
                    "j",
                    "min_delta",
                    "max_delta",
                    "delta_at_prefix_one",
                    "unsigned_sum",
                    "abs_sum",
                    "sum_2",
                    "sum_32",
                ]
            )
            sign_out.writerows(signed)
