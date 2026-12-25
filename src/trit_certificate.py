"""Certify roots and bound the fourth moment using the doubling recurrence."""

import csv
import sys
from fractions import Fraction as F
from math import floor
from pathlib import Path
from subprocess import check_output

UNIT = 1 << 59
RADIX = 32768
DEPTH = 19
TILT = F(637, 1000)
ERROR = F(1, 10**10)
ROOT = Path(__file__).resolve().parents[1]


def atan_recip(n):
    terms = [F((-1) ** j, (2 * j + 1) * n ** (2 * j + 1)) for j in range(23)]
    return sum(terms[:-1]), sum(terms)


def pi_bounds():
    a, b = atan_recip(5)
    c, d = atan_recip(239)
    return 16 * a - 4 * d, 16 * b - 4 * c


def root_pair(x):
    # Enclose 2*pi*x using Machin's identity and evaluate at a dyadic point.
    a, b = pi_bounds()
    n = floor(2 * x * a * (1 << 90))
    angle = F(n, 1 << 90)
    assert 0 <= angle <= 7 and 2 * x * b - angle < F(1, 1 << 85)
    terms = [F(1)]
    for j in range(1, 65):
        terms.append(terms[-1] * angle / j)
    assert terms[-1] < F(1, 1 << 85)
    return tuple(
        round(UNIT * sum((-1) ** j * z for j, z in enumerate(terms[k:64:2])))
        for k in (0, 1)
    )


def seed(r):
    m = 3**r
    return r, *root_pair(F(1, m)), *root_pair(F(RADIX % m, m))


def rows():
    seeds = [seed(r) for r in range(1, DEPTH + 1)]
    raw = check_output(
        [ROOT / "build" / "trit_fourth"],
        text=True,
        input="".join(" ".join(map(str, row)) + "\n" for row in seeds),
    )
    for row, got in zip(seeds, csv.reader(raw.splitlines()), strict=True):
        r, energy = map(int, got)
        assert r == row[0]
        yield (*row, energy)


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "r",
            "root_real",
            "root_imag",
            "stride_real",
            "stride_imag",
            "fourth_numerator",
        ]
    )
    writer.writerows(rows())
