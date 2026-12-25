"""Link identities, the high digit histogram and its translated neighbourhood."""

import csv
import itertools
import sys
from collections import Counter, defaultdict
from functools import cache

from compatible_middle import constant
from completion_cells import sample
from shared_digits import parity

CASES = [(12, 8, 8), (19, 12, 18), (19, 12, 14), (19, 12, 10), (19, 12, 6)]
HEADER = [
    "m",
    "k",
    "h",
    "j",
    "r",
    "B",
    "c",
    "f",
    "length",
    "v",
    "M",
    "nu_count",
    "prefixes",
    "middle",
    "tails",
    "bins",
    "peak",
    "ninth",
    "middle_smoothed2",
    "hits_smoothed2",
    "max_correction",
]


def restore(link, weight):
    """Return gaps preceding the last generator, or None if no solution."""
    gaps = []
    while weight > 1:
        remainder = link - 3 ** (weight - 1)
        if remainder <= 0 or remainder & 1:
            return None
        gap = (remainder & -remainder).bit_length() - 1
        gaps.append(gap)
        link = remainder >> gap
        weight -= 1
    return tuple(gaps) if weight == 1 and link == 1 else None


def reconstitute():
    def solutions(link):
        return [
            g
            for w in range(1, link.bit_length() + 1)
            if (g := restore(link, w)) is not None
        ]

    assert solutions(13) == []
    assert solutions(5) == [(1,)]
    assert solutions(19) == [(4,), (1, 1)]
    for word in range(1, 1 << 15, 2):
        positions = [i for i in range(15) if (word >> i) & 1]
        gaps = tuple(y - x for x, y in itertools.pairwise(positions))
        assert restore(constant(word), len(positions)) == gaps


def concatenate(a, b):
    """Pairs (word, length), with the first shortcut in the units bit."""
    return (a[0] + (b[0] << a[1]), a[1] + b[1])


def check_commutators():
    pairs = edges = 0
    for n in range(2, 11):
        for w in range(1 << n):
            for l in range(1, n):
                left = w % (1 << l), l
                right = w >> l, n - l
                a = left[0].bit_count()
                b = right[0].bit_count()
                p, q = constant(left[0]), constant(right[0])
                assert constant(w) == 3**b * p + 2**l * q
                assert (
                    constant(w) - constant(concatenate(right, left)[0])
                    == (2**l - 3**a) * q - (2 ** (n - l) - 3**b) * p
                )
                pairs += 1
                if w >> (l - 1) & 3 == 1:
                    swapped = w + (1 << (l - 1))
                    assert constant(swapped) - constant(w) == 2 ** (l - 1) * 3**b
                    edges += 1
    return pairs, edges


@cache
def audited(m, k, h):
    D = 3**k
    A = 1 << (m + h)
    inv = pow(A, -1, D)
    results = []
    for w, C in sample(m, k):
        y = C * inv % D
        x = (A * y - C) // D
        assert x == A * y // D - C // D
        assert x % (1 << m) == -C * pow(D, -1, 1 << m) % (1 << m)
        assert parity(x, m) == w
        u = 0
        corr = []
        for i in range(m + 1):
            S = constant(w >> i)
            R = 3 ** (k - u)
            assert R * x + S == A * y >> i
            corr.append(S // R)
            assert x == (A * y // (R << i)) - corr[-1]
            if i < m:
                u += x & 1
                x = (3 * x + 1) // 2 if x & 1 else x // 2
        assert x == y << h
        results.append((w, y, max(corr)))
    return results


def convolve(a, b, m):
    out = Counter()
    for x, f in a.items():
        for y, g in b.items():
            out[(x + y) % m] += f * g
    assert sum(out.values()) == sum(a.values()) * sum(b.values())
    return out


def square(c):
    return sum(t * t for t in c.values())


def rows(m, k, h, histograms=None):
    D = 3**k
    V = (D + k * D // (3 << m)) >> h
    G, j = 1, 0
    while G * 3 <= 2 * V + 1:
        j += 1
        G *= 3
    r = j // 3
    L = G * 3**r
    data = audited(m, k, h)
    groups = defaultdict(list)
    for w, y, err in data:
        a = m
        while (w >> a).bit_count() < j + r:
            a -= 1
        c = y % L // G
        if a:
            groups[a, c].append((w, y, err))
    for a, c in sorted(groups, reverse=True):
        B = m - a
        mu = 1 << (h + B)
        # Use the end of the prefix as the right cut. For a short sample
        # choose the left cut by the number of remaining ones.
        v = min(k - j - r, 2 * j)
        if v == 0:
            continue
        target = k - j - r - v
        f = max(i for i in range(a) if (1 << i) <= 3**target)
        n = a - f
        M = 3**v
        unit = pow(2, -n, M)
        copies = Counter()
        E = set()
        T = set()
        P = set()
        peak = 0
        for w, y, err in groups[a, c]:
            if (w % (1 << f)).bit_count() != target:
                continue
            p = constant((w % (1 << a)) >> f)
            t = constant(w >> a)
            E.add(w % (1 << f))
            P.add(p)
            T.add(t)
            low = pow(mu, -1, L) * t % L
            assert y % L == low and low // G == c
            key = (mu * (y // L)) % M
            assert key == (unit * p + (t - mu * low) // L) % M
            copies[key] += 1
            peak = max(peak, err)
        if not copies:
            continue
        links = Counter(unit * p % M for p in P)
        tail = Counter((t - mu * (pow(mu, -1, L) * t % L)) // L % M for t in T)
        direct = convolve(links, tail, M)
        assert copies == Counter({k: len(E) * x for k, x in direct.items()})
        shifts = Counter((mu * i // L) % M for i in range(G))
        blurred = convolve(links, shifts, M)
        expanded = convolve(copies, shifts, M)
        assert square(expanded) <= square(blurred) * (len(E) * len(T)) ** 2
        if histograms is not None:
            histograms[B, c] = (links, copies, blurred, expanded)
        yield (
            m,
            k,
            h,
            j,
            r,
            B,
            c,
            f,
            n,
            v,
            M,
            G,
            len(E),
            len(P),
            len(T),
            len(copies),
            max(copies.values()),
            sum(x**9 for x in copies.values()),
            square(blurred),
            square(expanded),
            peak,
        )


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    for case in CASES:
        out.writerows(rows(*case))
