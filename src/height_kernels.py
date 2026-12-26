"""Certify odd shifts using the two possible changes of relative slope."""

import csv
import sys
from fractions import Fraction as F
from itertools import groupby
from math import ceil, comb
from subprocess import PIPE, Popen

from carry_pressure import ROOT

START = 19
STOP = 64
BITS = 5
WIDTH = 16
SCALE = 1 << 19
GRID = 1 << 42
PARAMS = {9: F(".6293071"), 17: F(".5985")}


def lists(
    t, start=START, stop=STOP, bits=BITS, width=WIDTH, first=None, *, credit=False
):
    if credit and first is None:
        raise ValueError("credit requires a first output depth")
    w = [
        ceil(SCALE * (2 * t) ** i * (2 - 2 * t) ** (start - i))
        for i in range(start + 1)
    ]
    assert (
        max(w) < 998244353
        and sum(comb(start, i) * v**2 for i, v in enumerate(w)) < 998244353 * 3221225473
    )
    flags = [] if first is None else ["--credit" if credit else "--staged", str(first)]
    with Popen(
        [ROOT / "build/height_kernels"] + flags, stdin=PIPE, stdout=PIPE, text=True
    ) as child:
        args = [start, stop, bits, width, t.numerator, t.denominator, *w]
        child.stdin.write(" ".join(map(str, args)) + "\n")
        child.stdin.close()
        data = (tuple(map(int, line.split())) for line in child.stdout)
        for key, group in groupby(data, lambda row: row[:2]):
            yield key, list(group)
        if child.wait():
            raise RuntimeError("slope kernel failed")


def total(rows, q, r):
    # Combine the residue classes and re-sort the two lists separately.
    a = sorted((u, n) for _, _, _, n, u, _ in rows)
    d = sorted((v, n) for _, _, _, n, _, v in rows)
    x = y = 0
    value = volume = 0
    while a or x:
        if not x:
            u, x = a.pop()
        if not y:
            v, y = d.pop()
        z = min(x, y)
        value += z * ((u + v) ** q + (u - v) ** q - 2 * u**q)
        volume += z
        x -= z
        y -= z
    assert not d and y == 0 and volume == 1 << (r - 1)
    return value


def output():
    for q, t in PARAMS.items():
        for (r, slope), rows in lists(t):
            yield q, t.numerator, t.denominator, r, slope, total(rows, q, r)


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["order", "num", "den", "depth", "slope_power", "numerator"])
    out.writerows(output())
