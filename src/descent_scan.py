"""Check 2 <= x < 2**bits for first strict shortcut descent through depth."""

import argparse
import csv
import sys
from pathlib import Path
from subprocess import check_output

ROOT = Path(__file__).resolve().parents[1]
HEADER = [
    "b",
    "starts",
    "open",
    "first_open",
    "max_steps",
    "least_argmax",
    "different_drop",
    "peak",
    "least_at_peak",
]


def thresholds(depth):
    k = 0
    d = 1
    for t in range(1, depth + 1):
        if d < 1 << t:
            k += 1
            d *= 3
        assert d // 3 < 1 << t < d
        yield k


def run(bits=26, depth=2048):
    args = " ".join(map(str, [bits, depth, *thresholds(depth)]))
    rows = check_output([ROOT / "build/descent_scan"], input=args + "\n", text=True)
    return [tuple(map(int, row)) for row in csv.reader(rows.splitlines())]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=26)
    parser.add_argument("--depth", type=int, default=2048)
    args = parser.parse_args()
    if not 2 <= args.bits <= 63 or args.depth < 1:
        parser.error("require 2 <= bits <= 63 and depth >= 1")
    results = run(args.bits, args.depth)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    out.writerows(results)
