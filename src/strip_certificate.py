"""Certified roots and strip fourth moments from the segmented orbit."""

import csv
import sys
from fractions import Fraction as F
from subprocess import PIPE, Popen

from trit_certificate import ROOT, root_pair

DEPTH = 21
RADIX = 1 << 17
TILT = F(631, 1000)


def seed(r):
    m = 3**r
    return r, *root_pair(F(1, m)), *root_pair(F(RADIX % m, m))


def rows():
    seeds = [seed(r) for r in range(1, DEPTH + 1)]
    with Popen(
        [ROOT / "build" / "strip_moments"], stdin=PIPE, stdout=PIPE, text=True
    ) as child:
        child.stdin.write("".join(" ".join(map(str, s)) + "\n" for s in seeds))
        child.stdin.close()
        for s, row in zip(seeds, csv.reader(child.stdout), strict=True):
            j, y = map(int, row)
            assert j == s[0]
            yield (*s, y)
        if child.wait():
            raise RuntimeError("orbit counter failed")


if __name__ == "__main__":
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(
        [
            "r",
            "root_real",
            "root_imag",
            "stride_real",
            "stride_imag",
            "fourth_numerator",
        ]
    )
    w.writerows(rows())
