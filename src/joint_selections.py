"""Exact counts of pairs passing every selection in the same union.

The C++ scanner groups rows only after computing the full two integer halves.
Use --raw build/joint-selections-raw to re-tabulate a saved scanner run.
"""

import argparse
import csv
import subprocess
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path

from four_block import future_threshold
from scatter import limits

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
SHELLS = range(10, 35, 2)
FIELDS = {
    "shells": "m e N H labels repeated largest different_Z equal_Z",
    "hist": "m e C different_Z equal_Z",
    "unions": "m e size choices hits equal_Z_hits",
    "bases": "m e i j pass ext2 ext3 ext4 ext5",
}


def inputs(shells=SHELLS):
    lines = []
    for m in shells:
        a, f = limits(m)
        tail = future_threshold(m)
        lines.append(
            f"{m} {tail} " + " ".join(f"{x} {y}" for x, y in zip(a[1:], f[1:]))
        )
    return "\n".join(lines) + "\n"


def scan(shells=SHELLS):
    return subprocess.run(
        [ROOT / "build/joint_selections"],
        input=inputs(shells),
        capture_output=True,
        text=True,
        check=True,
    ).stdout


def parse(raw):
    summary, counts = {}, defaultdict(dict)
    for line in raw.splitlines():
        tag, *fields = line.split()
        m, e, *row = map(int, fields)
        if tag == "H":
            summary[m, e] = row
        else:
            assert tag == "C"
            c, i, j, d, z = row
            counts[m, e, i, j][c] = d, z
    return summary, counts


def tabulate(raw):
    summary, counts = parse(raw)
    results = {k: [] for k in FIELDS}
    for (m, e), stats in summary.items():
        b = (m + 19) // 20
        hist = counts[m, e, m, m]
        D = sum(d for d, z in hist.values())
        Z = sum(z for d, z in hist.values())
        results["shells"].append((m, e, *stats, D, Z))
        for c in range(m + 1):
            results["hist"].append((m, e, c, *hist.get(c, (0, 0))))
        hits = []
        for r in range(m + 1):
            h = sum(d * comb(c, r) for c, (d, z) in hist.items())
            equal = sum(z * comb(c, r) for c, (d, z) in hist.items())
            hits.append(h)
            results["unions"].append((m, e, r, comb(m, r), h, equal))

        total = [0] * 5
        for I in combinations(range(m), b):
            i, j = I if b == 2 else (I[0], m)
            filt = counts[m, e, i, j]
            columns = []
            for k in range(1, 6):
                num = sum(d * comb(c - b, (k - 1) * b) for c, (d, z) in filt.items())
                columns.append(num)
                total[k - 1] += num
            results["bases"].append((m, e, i, j if b == 2 else "", *columns))
        # Count (pair, I subset U) in the two possible orders.
        for k, value in enumerate(total, 1):
            assert value == hits[k * b] * comb(k * b, b)
    return results


def show_summary(results):
    print(" m  e  distinct-end pairs    mean pairs per U through five selections")
    sums = {(m, e): d for m, e, *_, d, z in results["shells"]}
    for key, d in sums.items():
        m, e = key
        b = (m + 19) // 20
        rates = [
            Fraction(h, n)
            for i, j, r, n, h, z in results["unions"]
            if (i, j) == key and r in range(b, 5 * b + 1, b)
        ]
        print(
            f"{m:2d} {e:2d} {d:14d}     " + " ".join(f"{float(x):.6g}" for x in rates)
        )


def output(results):
    for name, rows in results.items():
        with (DATA / f"joint_selections_{name}.csv").open("w", newline="") as file:
            out = csv.writer(file, lineterminator="\n")
            out.writerow(FIELDS[name].split())
            out.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path)
    args = parser.parse_args()
    tables = tabulate(args.raw.read_text() if args.raw else scan())
    assert (34, 2) in [r[:2] for r in tables["shells"]]
    output(tables)
    show_summary(tables)
