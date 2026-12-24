"""Certify shift grouping with upper address arcs in the exact endpoint formula."""

from __future__ import annotations

import argparse
import csv
import itertools
import subprocess
import sys
from functools import cache
from math import log2
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIRST = 365
LAST = 419
N = 50
HEADER = ["m", "k", "starts", "Y", "h", "prefixes", "n", "grid_bits", "row_bound"]
ARCS = ["m", "h", "n", "grid_bits", "weight", "words", "width", "peak"]


@cache
def minimum(i):
    w = 0
    while 3**w < 1 << i:
        w += 1
    return w


@cache
def starts(m):
    a = [1]
    for t in range(1, m + 1):
        v = [0] + a + [0]
        a = [
            x + y if j >= minimum(t) else 0
            for j, (x, y) in enumerate(itertools.pairwise(v))
        ]
    return a


def second(m, k, levels):
    v = [1]
    b = [1]
    for t in range(m + 1, m + levels + 1):
        v = [0] + v + [0]
        v = [
            x + y if k + j >= minimum(t) else 0
            for j, (x, y) in enumerate(itertools.pairwise(v))
        ]
        b.append(sum(v))
    return b


def rounded(m, h, n, bits):
    """Keep exact lower and upper errors at each lattice vertex, in units of 1/modulus of a grid step."""
    mod = 1 << (m + h)
    g = 1 << bits
    inv = [pow(3**r, -1, mod) for r in range(n + 1)]
    errors = {0: (0, 0)}
    offsets = []
    for i in range(1, n + 1):
        new = {}
        for w in range(i, minimum(i) - 1, -1):
            even = errors.get(w)
            odd = errors.get(w - 1)
            shift = 0
            if odd is not None:
                phase = ((-inv[w] << (i - 1)) % mod) * g
                center = sum(even) if even is not None else 0
                shift = (phase * 2 + sum(odd) - center + mod) // (2 * mod)
                lo, hi = (x + phase - shift * mod for x in odd)
                if even is not None:
                    lo, hi = min(lo, even[0]), max(hi, even[1])
                new[w] = (lo, hi)
            else:
                new[w] = even
            offsets.append(shift % g)
        errors = new
    widths = {
        w: min(g, ((g << (m)) + hi - lo + mod - 1) // mod)
        for w, (lo, hi) in errors.items()
    }
    return offsets, widths


def count_arcs(m, h, n, bits):
    offsets, widths = rounded(m, h, n, bits)
    args = [n, bits, *offsets, *(widths[w] for w in sorted(widths))]
    run = subprocess.run(
        [ROOT / "build/endpoint_arcs"],
        text=True,
        input=" ".join(map(str, args)),
        check=True,
        capture_output=True,
    )
    out = []
    for line in run.stdout.splitlines():
        w, total, peak = map(int, line.split())
        assert total == starts(n)[w] and 0 < peak <= total
        out.append((m, h, n, bits, w, total, widths[w], peak))
    assert [x[4] for x in out] == sorted(widths)
    return out


@cache
def continuation(m, k, n):
    # Start at the requested output and traverse the prefix triangle backwards.
    v = [0] * k + [1]
    for i in range(m - 1, n - 1, -1):
        v.append(0)
        v = [v[j] + v[j + 1] if j >= minimum(i) else 0 for j in range(min(k, i) + 1)]
    return v


def cap(rows, m, k, bh):
    suffix = continuation(m, k, rows[0][2])
    return sum(
        min(words, peak * bh) * suffix[w]
        for *_, w, words, width, peak in rows
        if w < len(suffix)
    )


def score(m, a, b, bh, u):
    return (2945 * log2(u) + 95 * log2(a) + 31 * log2(bh) + 64 * log2(b)) / 95 - 30 * m


def success(m, a, b, bh, u):
    return u**2945 * a**95 * bh**31 * b**64 < 1 << (2850 * m)


def configurations(m, a, by):
    # Grid sizes are a search heuristic. Only the integer inequality in
    # success() decides acceptance. Try the least expensive adequate grid.
    options = []
    for j in range(1, 21):
        for bits in range(j + 4, 26):
            slack = 1 + 11.5 / (1 << (bits - j)) + 0.003 * 2 ** ((j - 13) / 2)
            gap = score(m, a, by[-1], by[j], a * slack * by[j] / 2**j)
            if gap < 0:
                options.append((bits, gap, j))
    for bits, _, h in sorted(options):
        yield h, bits


def generate(m, k):
    a = starts(m)[k]
    by = second(m, k, m)
    b = by[-1]
    if success(m, a, b, 1, a):
        return (m, k, a, b, 0, 1, 0, 0, a), []
    for h, bits in configurations(m, a, by):
        rows = count_arcs(m, h, N, bits)
        u = cap(rows, m, k, by[h])
        if success(m, a, b, by[h], u):
            return (m, k, a, b, h, by[h], N, bits, u), rows
    raise RuntimeError(f"No certificate found for {m, k}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arcs", type=Path, required=True)
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    with args.arcs.open("w", newline="") as stream:
        arcwriter = csv.writer(stream, lineterminator="\n")
        arcwriter.writerow(ARCS)
        for m in range(FIRST, LAST + 1):
            for k in range(minimum(m), 636 * m // 1000 + 1):
                row, rows = generate(m, k)
                writer.writerow(row)
                arcwriter.writerows(rows)
