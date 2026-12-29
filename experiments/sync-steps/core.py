"""Shared functions for the window and synchronization experiments."""

from pathlib import Path
from collections import defaultdict, Counter
from functools import cache
from math import comb, log2, fsum
from itertools import combinations_with_replacement
import csv, sys, numpy as np

OUT = Path("results")
BUILD = Path("build")


def save(name, header, rows):
    with (OUT / (name + ".csv")).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def read(path):
    with open(path) as fp:
        yield from csv.DictReader(fp)


def arr():
    return np.zeros((7, 109, 19), dtype=np.int64)


def ledger(fname, select=lambda k: True):
    D = defaultdict(arr)
    with (BUILD / fname).open() as fp:
        for line in fp:
            k, j, f, d, n = line.split()
            if select(k):
                D[k][int(j) - 1, int(f), int(d)] += int(n)
    return D


def join(L):
    r = defaultdict(arr)
    for v in L:
        for k, a in v.items():
            r[k] += a
    return r


def cost(a, b, scale=1):
    return log2(a / b) / scale if a > 0 and b > 0 else ""


def frac(a, b):
    return a / b if b > 0 else ""


@cache
def table(n, k=7):
    return np.array([[comb(i, j) for i in range(n + 1)] for j in range(k + 1)], float)


B = table(126)
hit = B[:, 18::-1]
F, D = np.indices((109, 19))
K = 126 - F
ENTER = B[7, K]
EXIT = B[7, K - D]
pastmatrix = [B[:, np.maximum(18 * j - np.arange(109), 0)] for j in range(7)]


def measure(hist, j):
    # q previous, a current. Return two 8x8 arrays. Each entry still needs
    # the common factor C(108-18j, 7-q-a) for unexposed letters.
    if hist.dtype.kind in "ui":
        left = pastmatrix[j].astype(np.int64).astype(object)
        right = hit.T.astype(np.int64).astype(object)
        joint = left @ hist.astype(object) @ right
        return np.outer(joint[:, 0], B[:, 18].astype(np.int64).astype(object)), joint
    joint = pastmatrix[j] @ hist @ hit.T
    return np.outer(joint[:, 0], B[:, 18]), joint


def tests(hist, j):
    E, Z = measure(hist, j)
    for q in range(min(7, 18 * j) + 1):
        for a in range(max(1, 7 - q - (108 - 18 * j)), 8 - q):
            yield q, a, E[q, a], Z[q, a]


def single(h):
    # Conditioning on exactly one selected letter in the current window.
    w = B[6, 108 - np.arange(109)]
    en = w @ h
    return en.sum() * 18, en @ (18 - np.arange(19))


def fullcost(h):
    return cost(int(h[-1].sum()) * comb(126, 7), (EXIT * h[-1]).sum(), 7)


@cache
def moment(m, u, v):
    # E C(number of matched letters,h) for two independent fixed-weight rows.
    n = 2 * m

    def C(n, k):
        return comb(n, k) if k >= 0 else 0

    return np.array(
        [
            comb(m, h)
            * sum(
                comb(2 * h, i) * C(n - 2 * h, u - i) * C(n - 2 * h, v - i)
                for i in range(2 * h + 1)
            )
            / (comb(n, u) * comb(n, v))
            for h in range(8)
        ]
    )


def combined_weight(path):
    # Group by identical totals and specified leading window weights.
    groups = Counter()
    with open(path) as f:
        for line in f:
            k, u, n, *w = map(int, line.split())
            groups[k, u - sum(w), tuple(w)] += comb(n, 2)
    N = Counter()
    ref = Counter()
    for (k, rem, ws), mass in groups.items():
        coeff = moment(126 - 18 * k, rem, rem)
        for w in ws:
            coeff = np.convolve(coeff, moment(18, w, w))[:8]
        N[k] += mass
        ref[k] += mass * coeff[7]
    return N, ref
