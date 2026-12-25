"""Upper certificates for complete bipartite averages with actual carries."""

import csv
import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement
from math import ceil, comb, factorial, prod
from pathlib import Path
from subprocess import check_output

from shared_digits import parity

ROOT = Path(__file__).resolve().parents[1]
SCALE = 1 << 17
UNIT = 1 << 60
BINARY_TILT = F(".6308")
BINARY_DEPTH = 20


def schedule():
    with (ROOT / "data/carry_orders.csv").open() as f:
        for j, l, t, b in list(csv.reader(f))[1:]:
            yield int(j), int(l), F(t), int(b)


def weights(b, t):
    return [ceil(SCALE * (2 * t) ** w * (2 - 2 * t) ** (b - w)) for w in range(b + 1)]


def pairs(b, t):
    a = weights(b, t)
    data = check_output(
        [ROOT / "build/carry_pairs"],
        input=(" ".join(map(str, [b, *a])) + "\n").encode(),
    )
    values = list(map(int, data.splitlines()))
    n = 1 << b
    assert len(values) == 1 + n // 2
    bound = sum(comb(b, w) * v * v for w, v in enumerate(a))
    assert values[0] == bound < 998244353 * 3221225473
    assert (
        2 * sum(values) - values[0] - values[-1]
        == sum(comb(b, w) * v for w, v in enumerate(a)) ** 2
    )
    return values


def primitive(b, t):
    c = pairs(b, t)
    # c[n//2 - j] = c[n//2 + j]. Average the squared half-difference.
    return F(
        sum((x - y) ** 2 for x, y in zip(c[:-1], reversed(c))),
        2 * (1 << b) ** 3 * SCALE**4,
    )


def two_columns(b, t):
    c = pairs(b, t)
    return F(
        2 * sum(v**9 for v in c) - c[0] ** 9 - c[-1] ** 9, (1 << b) ** 10 * SCALE**18
    )


@cache
def histograms(b, r):
    # Translate the first of the r shifts to zero and sort the others.
    # At each column only the total parity weight over r rows is needed.
    n = 1 << b
    w = [parity(x, b).bit_count() for x in range(n)]
    rows = [bytes(w[i:] + w[:i]) for i in range(n)]
    blocks = Counter()
    # Bytewise addition without carries since b*r<256.
    assert b * r < 256
    packed = [int.from_bytes(row, "little") for row in rows]
    for ts in combinations_with_replacement(range(n), r - 1):
        shifts = (packed[0] + sum(packed[i] for i in ts)).to_bytes(n, "little")
        blocks[bytes(sorted(shifts))] += factorial(r - 1) // prod(
            factorial(z) for z in Counter(ts).values()
        )
    assert sum(blocks.values()) == n ** (r - 1)
    return blocks


def upper_power(a, l):
    # All intermediate products rounded up on the same dyadic grid.
    v = UNIT
    while l:
        if l % 2:
            v = (v * a + UNIT - 1) // UNIT
        l //= 2
        if l:
            a = (a * a + UNIT - 1) // UNIT
    return v


def array_bound(b, t, l):
    r, L = sorted((9, l))
    n = 1 << b
    # One edge product with total weight w among r inputs, in units
    # of 2^-60. All arithmetic until final printing uses integers.
    vals = [
        ceil(UNIT * (2 * t) ** w * (2 - 2 * t) ** (b * r - w)) for w in range(b * r + 1)
    ]
    total = 0
    for row, count in histograms(b, r).items():
        v = (sum(vals[x] for x in row) + n - 1) // n
        total += count * upper_power(v, L)
    return F(total, UNIT * n ** (r - 1))


def rows():
    x = primitive(BINARY_DEPTH, BINARY_TILT)
    yield -1, x.numerator, x.denominator
    for j, l, t, b in schedule():
        y = two_columns(b, t) if l == 2 else array_bound(b, t, l)
        yield j, y.numerator, y.denominator


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["block", "upper_numerator", "denominator"])
    out.writerows(rows())
