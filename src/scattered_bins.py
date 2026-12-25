"""Exact Collatz bin incidences and simultaneous replacements at two cuts."""

import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from math import perm

from compatible_middle import constant

# Short entropy depths let several choices occur even in these small groups.
CASES = [
    (12, 8, 8, 2),
    (19, 12, 18, 2),
    (19, 12, 10, 4),
    (19, 12, 8, 9),
    (19, 12, 6, 16),
    (22, 14, 20, 2),
    (22, 14, 12, 4),
    (22, 14, 10, 9),
    (22, 14, 8, 32),
]
HEADER = [
    "m",
    "k",
    "h",
    "threshold",
    "J",
    "j",
    "r",
    "groups",
    "words",
    "occupied",
    "peak",
    "heavy_bins",
    "hits",
    "prefix",
    "changes",
    "keys",
    "max_common",
    "ordered_nines",
]


@cache
def paths(m, k):
    """Generate admissible parity strings by their first unspecified bit."""

    def visit(i, w, u, c):
        if w > k or w + m - i < k or 3**w < 1 << i:
            return
        if i == m:
            assert w == k and constant(u) == c
            yield u, c
            return
        yield from visit(i + 1, w, u, c)
        yield from visit(i + 1, w + 1, u + (1 << i), 3 * c + (1 << i))

    return list(visit(0, 0, 0, 0))


def groups(m, k, h):
    D = 3**k
    A = 1 << (m + h)
    inv = pow(A, -1, D)
    V = (D + k * D // (3 << m)) >> h
    J = V.bit_length() - 1
    j, G = 0, 1
    while 3 * G <= 2 * V + 1:
        j, G = j + 1, 3 * G
    r = j // 3
    L = G * 3**r
    R = D // G
    assert j >= 1 and j + r <= k
    classes = defaultdict(dict)
    for w, C in paths(m, k):
        a = m
        while (w >> a).bit_count() < j + r:
            a -= 1
        f = max(0, a - 2 * J)
        y = C * inv % D
        classes[a, (w % (1 << f)).bit_count()][w] = y
    # Recover each full histogram from the Cartesian factors, using the
    # high quotient of the translated suffix rather than its residue.
    for (a, _), words in classes.items():
        heads = {w % (1 << a) for w in words}
        tails = {w >> a for w in words}
        assert len(heads) * len(tails) == len(words)
        mu = 1 << (m - a + h)
        P = Counter(constant(u) * inv % (D // L) for u in heads)
        T = Counter(constant(u) * pow(mu, -1, D) % D for u in tails)
        reconstructed = Counter()
        for x, hits in P.items():
            for t, copies in T.items():
                c = (t % L) // G
                z = (x + t // L) % (D // L)
                reconstructed[c + 3**r * z] += hits * copies
        assert reconstructed == Counter(y // G for y in words.values())
    return J, j, r, G, R, classes


@cache
def minimum(u, n):
    # The index and its weight together specify the minimum height.
    index = min(
        range(n + 1), key=lambda i: Fraction(3 ** ((u % (1 << i)).bit_count()), 1 << i)
    )
    return index, (u % (1 << index)).bit_count()


def moves(words, cutoff, a, m, k, h, G, R, prefix):
    """Count ordered pairs whose words coincide off one interval."""
    i, n = (0, a) if prefix else (m - 7, 7)
    mask = ((1 << n) - 1) << i
    bins = Counter(y // G for y in words.values())
    parts = defaultdict(list)
    for w, y in words.items():
        if bins[y // G] < cutoff:
            continue
        u = (w & mask) >> i
        key = (w & ~mask, minimum(u, n))
        parts[key].append((constant(u), y))
    D = G * R
    mult = Counter()
    for (outside, _), choices in parts.items():
        unit = (
            pow(1 << (m + h - i), -1, D) * 3 ** ((outside >> (i + n)).bit_count()) % D
        )
        for x, y in choices:
            z = y // G
            for new, t in choices:
                if z == t // G:
                    continue
                d = new - x
                step = unit * d % D
                assert (y + step) % D == t
                assert (t // G - z) % R in (step // G, (step // G + 1) % R)
                assert (t % G - y % G) % D == (step - G * (t // G - z)) % D
                if prefix:
                    assert t % G == y % G
                # Each fixed source word and d determine at most one replacement.
                mult[z, d, t // G] += 1
    return mult


def rows(m, k, h, cutoff):
    J, j, r, G, R, classes = groups(m, k, h)
    sizes = [
        n
        for words in classes.values()
        for n in Counter(y // G for y in words.values()).values()
    ]
    heavy = [n for n in sizes if n >= cutoff]
    for prefix in [1, 0]:
        changes = keys = peak = nines = 0
        for (a, _), words in classes.items():
            cnt = moves(words, cutoff, a, m, k, h, G, R, prefix)
            changes += sum(cnt.values())
            keys += len(cnt)
            peak = max(peak, max(cnt.values(), default=0))
            nines += sum(perm(v, 9) for v in cnt.values())
        yield (
            m,
            k,
            h,
            cutoff,
            J,
            j,
            r,
            len(classes),
            sum(sizes),
            len(sizes),
            max(sizes),
            len(heavy),
            sum(heavy),
            prefix,
            changes,
            keys,
            peak,
            nines,
        )


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    for case in CASES:
        out.writerows(rows(*case))
