"""Count (18) by a common anchor and compare with exact integer equality."""

import csv
import sys
from collections import Counter
from functools import cache
from itertools import product
from math import prod

from lift_cycles import problem

CASES = [(19, (s,)) for s in (6, 9, 10, 13)] + [(19, (6, 13)), (19, (4, 8, 12, 16))]
# The examples use all words, including multiplicities, and stars at slot 1.


def blocks(steps, weights):
    return tuple(zip(steps, weights, steps[1:], weights[1:], strict=False))


@cache
def strings(s, W, end, f):
    # Local input, local constant, and integer endpoint from the local input.
    b = end - s
    out = []
    if not 0 <= f - W <= b or 3**f < 1 << end:
        return out
    for x in range(1 << b):
        a = x
        w = W
        for j in range(s + 1, end + 1):
            w += a % 2
            a = (3 * a + 1) // 2 if a % 2 else a // 2
            if w > f or w + end - j < f or 3**w < 1 << j:
                break
        else:
            out.append((x, (a << b) - 3 ** (f - W) * x, a))
    return out


def profiles(m, k, starts):
    times = (0, *starts, m)
    for ws in product(*(range(s + 1) for s in starts)):
        counts = (0, *ws, k)
        desc = blocks(times, counts)
        if all(strings(*b) for b in desc):
            yield desc


def width(m, k, d):
    _, W, end, _ = d
    if end == m:
        return 3 ** (k - W)
    L = (3**W - 1).bit_length()
    return 1 << max(0, end - L)


def tag(m, k, h, d, item, v):
    s, W, end, _ = d
    x, _, a = item
    n = width(m, k, d)
    if end == m:
        return (a - (v << h)) % n
    L = (3**W - 1).bit_length()
    return (((v << (m + h - L)) // 3 ** (k - W)) - (x >> (L - s))) % n


@cache
def factors(m, k, h, V, d, v):
    s, W, end, _ = d
    group = strings(*d)
    n = width(m, k, d)
    L = (3**W - 1).bit_length()
    base = 3 ** (k - W) << L

    def passes(t, u, y):
        x, _, a = t
        z, _, c = y
        if end == m:
            return (a - c - ((v - u) << h)) % n == 0
        if n == 1:
            return True
        digit = (x - z) >> (L - s)
        e = (((v - u) << (m + h)) - base * digit) % (base * n)
        return 3 * min(e, base * n - e) <= (9 + W) * 3**k

    return [
        [sum(passes(t, u, y) for y in group) for u in range(-V, V + 1)] for t in group
    ]


def carried(m, k, h, desc, V):
    """Determine each partner block from its incoming quotient and the anchor."""
    D = 3**k
    rem = [(v << (m + h)) % D for v in range(-V, V + 1)]
    steps = []
    for s, W, end, f in desc:
        mul = 3 ** (k - f)
        b = end - s
        group = strings(s, W, end, f)
        table = {c * mul % (1 << b): c * mul for _, c, _ in group}
        assert len(table) == len(group)
        steps.append((b, table))
    result = 0
    for anchor in product(*(table.values() for _, table in steps)):
        for first in rem:
            partners = 0
            for second in rem:
                state = second - first
                for a, (b, table) in zip(anchor, steps, strict=True):
                    state += a
                    u = table.get(state % (1 << b))
                    if u is None:
                        break
                    state = (state - u) >> b
                else:
                    partners += state == 0
            result += partners**8
    return result


def count(m, k, h, desc):
    Q, D = 1 << m, 3**k
    V = (D + k * D // (3 * Q)) >> h
    A = Q << h
    tags = Counter()
    hits = Counter()
    joint = 0
    lifts = range(-V, V + 1)
    for v in lifts:
        arrays = [factors(m, k, h, V, d, v) for d in desc]
        for rows in product(*arrays):
            partners = sum(prod(p) for p in zip(*rows, strict=True))
            joint += partners**8
        for items in product(*(strings(*d) for d in desc)):
            c = sum(
                (x[1] << d[0]) * 3 ** (k - d[3])
                for x, d in zip(items, desc, strict=True)
            )
            hits[c - A * v % D] += 1
            tags[
                tuple(tag(m, k, h, d, x, v) for d, x in zip(desc, items, strict=True))
            ] += 1
    n = prod(len(strings(*d)) for d in desc)
    size = prod(width(m, k, d) for d in desc)
    assert sum(tags.values()) == sum(hits.values()) == (2 * V + 1) * n
    equal = sum(t**9 for t in tags.values())
    exact = sum(t**9 for t in hits.values())
    assert exact == carried(m, k, h, desc, V)
    assert max(equal, exact) <= joint and equal * size**8 >= ((2 * V + 1) * n) ** 9
    return n, size, equal, joint, exact


def rows():
    for m, starts in CASES:
        k, h, _ = problem(m)
        for desc in profiles(m, k, starts):
            weights = [d[1] for d in desc[1:]]
            yield (
                m,
                k,
                h,
                len(starts),
                *starts,
                *([0] * (4 - len(starts))),
                *weights,
                *([0] * (4 - len(starts))),
                *count(m, k, h, desc),
            )


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "m",
            "k",
            "h",
            "cuts",
            "s1",
            "s2",
            "s3",
            "s4",
            "w1",
            "w2",
            "w3",
            "w4",
            "words",
            "bins",
            "equal_tags",
            "joint",
            "exact",
        ]
    )
    out.writerows(rows())
