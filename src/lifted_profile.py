"""Signed correlations at every pair of dyadic and ternary resolutions."""

import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HEADER = ["m", "k", "j", "i", "X", "Y", "denominator"]
for name in ("projected", "residual"):
    HEADER.extend(f"{name}_{s}" for s in ("max_abs", "sum_2", "sum_32"))


def ranks(m, k):
    """Yield rank numerators for the averages P_i in order of increasing i."""
    command = [ROOT / "build/lifted_ranks", str(m), str(k)]
    with subprocess.Popen(command, stdout=subprocess.PIPE) as proc:
        x, y = map(int, proc.stdout.readline().split())
        for i in range(k + 2):
            vector = list(map(int, proc.stdout.readline().split()))
            if len(vector) != 1 << m or sum(vector) != 3**i * x * y:
                raise ValueError("Mismatched rank vector")
            yield i, x, y, vector
        if proc.stdout.read() or proc.wait():
            raise ValueError("Rank counter failed")


def moments(values):
    return max(map(abs, values)), sum(a * a for a in values), sum(a**32 for a in values)


def profile(m, k):
    raw = {}
    for i, x, y, vector in ranks(m, k):
        scale = 3**i
        for j in reversed(range(m)):
            n = 1 << j
            projected = [a - b for a, b in zip(vector, vector[n:])]
            if not i:
                raw[j] = projected
            residual = [a * scale - b for a, b in zip(raw[j], projected)]
            # Each difference is divided by 3^i * 2^(m-j) in the paper.
            yield (
                m,
                k,
                j,
                i,
                x,
                y,
                scale << (m - j),
                *moments(projected),
                *moments(residual),
            )
            vector = [a + b for a, b in zip(vector, vector[n:])]


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    for params in ((10, 7), (19, 12)):
        out.writerows(sorted(profile(*params)))
