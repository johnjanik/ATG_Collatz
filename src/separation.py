"""Finite separation certificates for projected first-block Collatz endpoints."""

import csv
import sys
from itertools import pairwise


def critical_weight(m):
    lo, hi = 0, m
    while lo < hi:
        mid = (lo + hi) // 2
        if 3**mid >= 1 << m:
            hi = mid
        else:
            lo = mid + 1
    return lo


def entropy_depth(m, k):
    return (m**m // (k**k * (m - k) ** (m - k))).bit_length() - 1


def lattice(d, step, limit):
    """Two adjacent convergents enclosing the denominator limit."""
    a, b = d, step % d
    u, v = 0, 1
    while b:
        q, t = divmod(a, b)
        w = u + q * v
        if w > limit:
            return v, b, w, t
        a, b = b, t
        u, v = v, w
    raise ValueError("Period does not exceed the limit")


def separation(m, k, h):
    """Find the smallest cut certified by the modular distance test."""
    d = 3**k
    q = 1 << m
    limit = d * (3 * q - 3 + k) // (3 * q << h)
    if not 0 < limit < d:
        raise ValueError("Bad lift bound")
    # Pigeonholing limit+1 points on a circle gives min gap <= d/(limit+1).
    n = (k * (limit + 1) // 3).bit_length()
    while n <= m:
        v, b, w, t = lattice(d, pow(2, m + h - n, d), limit)
        if (3 * b << n) > k * d:
            return n, limit, v, b, w, t
        n += 1
    raise ValueError("No certified cut")


def viable_counts(n):
    row = [1]
    counts = [1]
    threshold = 0
    for i in range(1, n + 1):
        threshold += 3**threshold < 1 << i
        row = [
            a + b if w >= threshold else 0
            for w, (a, b) in enumerate(pairwise([0, *row, 0]))
        ]
        counts.append(sum(row))
    return counts


def rows():
    records = []
    for m in (41, 128, 256, 512, 1024, 2048, 4096, 8192, 16384):
        for k in sorted({critical_weight(m), 636 * m // 1000}):
            h = entropy_depth(m, k)
            cert = separation(m, k, h)
            records.append((m, k, h, *cert))
    counts = viable_counts(max(r[3] for r in records))
    for m, k, h, n, *values in records:
        # Hex keeps the certificates independent of Python's decimal conversion limit.
        yield [m, k, h, n, *(format(x, "x") for x in (*values, counts[n]))]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "m",
            "k",
            "h",
            "cut",
            "limit_hex",
            "v_hex",
            "b_hex",
            "w_hex",
            "t_hex",
            "prefixes_hex",
        ]
    )
    writer.writerows(rows())
