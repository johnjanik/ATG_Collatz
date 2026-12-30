"""Exhaustive follow-up for weighted agreements of distant integer pairs."""

import csv
import math
import subprocess
from collections import defaultdict
from fractions import Fraction as Q
from io import StringIO

from address_population import OUTPUT, ROOT, facts


def parameters(m):
    lo, hi = 0, 1 << m
    while hi > lo + 1:
        x = (lo + hi) // 2
        if x**100 <= 2 ** (47 * m):
            lo = x
        else:
            hi = x
    assert lo**100 <= 2 ** (47 * m) < hi**100
    _, _, _, a, k, *_ = facts(m)
    return " ".join(map(str, (m, k, lo, *a[1 : 2 * m + 1]))) + "\n"


def census(lengths):
    return subprocess.run(
        [ROOT / "build/address_pair_counts"],
        input="".join(map(parameters, lengths)),
        capture_output=True,
        text=True,
        check=True,
    ).stdout


def summarize(raw):
    with open(OUTPUT / "address_population_shells.csv") as f:
        pops = {int(r["m"]): int(r["N"]) for r in csv.DictReader(f)}
    by_block = defaultdict(lambda: [0] * 5)
    reference = {}
    for row in csv.DictReader(StringIO(raw)):
        m, j, L, a, pairs, _high, far, high_far = map(int, row.values())
        b = (m + 19) // 20
        if (m, j) not in reference:
            k = (237 * m + 999) // 1000
            reference[m, j] = Q(
                sum(
                    math.comb(L - b, i) * 3 ** (L - b - i)
                    for i in range(max(0, k - b), L - b + 1)
                ),
                4 ** (L - b),
            )
        weight = Q(4**b * math.comb(a, b), math.comb(L, b))
        v = by_block[m, j]
        v[0] += pairs
        v[1] += far
        v[2] += weight * far
        if 1000 * a >= 237 * m:
            v[3] += weight * far
            v[4] += weight * high_far
    for (m, j), values in by_block.items():
        scale = Q(2 ** (m // 4), pops[m] ** 2)
        p = reference[m, j]
        ratio = values[3] / (p * values[1])
        print(
            m,
            j,
            " ".join(f"{float(x * scale):.8f}" for x in values),
            f"{float(p):.8f} {float(ratio):.8f}",
        )
    for m in sorted({m for m, j in by_block}):
        pairs = sum(by_block[m, j][0] for j in range(8))
        far = sum(by_block[m, j][1] for j in range(8))
        print(f"m={m} totals across blocks, {pairs} ordered pairs and {far} distant")


if __name__ == "__main__":
    raw = census([20, 24, 28])
    (OUTPUT / "address_population_pairs.csv").write_text(raw)
    print("m block all far weighted restricted high_restricted p_ref ratio")
    summarize(raw)
