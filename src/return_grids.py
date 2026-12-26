"""Exact two-axis arrays from legal common changes on two four-step pieces."""

import csv
import sys
from collections import Counter
from itertools import product
from math import perm

from compatible_middle import constant

LENGTHS = range(28, 36)
HEADER = (
    "m",
    "k",
    "h",
    "tail_ones",
    "tails",
    "occupied",
    "peak",
    "bin_bits",
    "bins",
    "arrays",
    "max_base",
    "with_pairs",
    "ordered_pairs",
    "with_nines",
    "ordered_nines",
    "x_step",
    "y_step",
)


def tails(n, a):
    """Build the tail from its right end. Each suffix has strictly negative rise."""

    def build(j, v, x):
        if j == n:
            yield x
            return
        for bit in (0, 1):
            if v + bit <= a <= v + bit + n - j - 1 and 3 ** (v + bit) < 1 << (j + 1):
                yield from build(j + 1, v + bit, 2 * x + bit)

    yield from build(0, 0, 0)


def rows():
    for m in LENGTHS:
        k = next(k for k in range(m + 1) if 3**k >= 1 << m)
        d, h = 3**k, 15
        a = k - 9
        g = 3**a
        r = d // g
        upper = 2 * ((d + k * d // (3 << m)) >> h) + 1
        assert g <= upper < 3 * g
        inv = pow(2 ** (m + h), -1, d)
        source = Counter((inv * (constant(t) << 12) % d) // g for t in tails(m - 12, a))

        def shift(s, v, inv=inv, r=r):
            return inv * 4 * 2**s * 3**v % r

        sx, sy = shift(4, 3), shift(8, 0)
        bases = {}
        sizes = Counter()
        for x, y in product((7, 11), repeat=2):
            tally = Counter()
            for u in (7, 11):
                z0 = inv * constant(u + (x << 4) + (y << 8)) % r
                for z, n in source.items():
                    tally[(z + z0) % r] += n
            bases[(sx if x == 7 else -sx, sy if y == 7 else -sy)] = tally
            sizes.update(tally)
        for bits in sorted({(n - 1).bit_length() for n in sizes.values()}):
            band = {z for z, n in sizes.items() if (n - 1).bit_length() == bits}
            freq = Counter()
            for (u, v), tally in bases.items():
                assert len({0, u % r, v % r, (u + v) % r}) == 4
                for z, count in tally.items():
                    if all((z + t) % r in band for t in (0, u, v, u + v)):
                        freq[count] += 1
            yield (
                m,
                k,
                h,
                a,
                sum(source.values()),
                len(sizes),
                max(sizes.values()),
                bits,
                len(band),
                sum(freq.values()),
                max(freq, default=0),
                *(
                    x
                    for j in (2, 9)
                    for x in (
                        sum(n for c, n in freq.items() if c >= j),
                        sum(perm(c, j) * n for c, n in freq.items()),
                    )
                ),
                sx,
                sy,
            )


if __name__ == "__main__":
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(HEADER)
    w.writerows(rows())
