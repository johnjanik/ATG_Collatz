"""Check the binary shifts in every collision of two smoothed middle words."""

import csv
import sys
from collections import defaultdict
from math import ceil

from compatible_middle import constant
from scattered_bins import paths

# n, weight, j, exponent of L, exponent of mu. L=1 tests a terminal block.
CASES = [
    (8, 6, 2, 2, 23),
    (11, 7, 2, 2, 55),
    (12, 8, 2, 3, 64),
    (12, 8, 2, 0, 20),
    (14, 9, 2, 2, 64),
    (14, 9, 2, 0, 20),
    (17, 11, 2, 2, 57),
    (17, 11, 2, 0, 57),
]
HEADER = (
    "n",
    "v",
    "j",
    "L_exponent",
    "mu_exponent",
    "blocks",
    "middle",
    "smoothed_bins",
    "peak",
    "square_sum",
    "same_label",
    "transitions",
    "max_initial_error",
)


def states(u, n):
    ans = [u]
    for _ in range(n):
        u = (3 * u + 1) // 2 if u % 2 else u // 2
        ans.append(u)
    return ans


def row(n, v, j, l, h):
    M, G, L, mu = 3**v, 3**j, 3**l, 1 << h
    Q = 1 << n
    J = G.bit_length() - 1
    count = ceil(n / J)
    assert count <= 9
    cuts = [n * i // count for i in range(count + 1)]
    bins = defaultdict(list)
    for w, x in paths(n, v):
        xs = states(-x * pow(M, -1, Q) % Q, n)
        assert w == sum((xs[i] & 1) << i for i in range(n))
        weights = tuple((w % (1 << i)).bit_count() for i in cuts)
        for label in range(G):
            shift = mu * label // L
            z = (pow(Q, -1, M) * x + shift) % M
            bins[z].append((label, x, w, xs, weights))
    equal = checked = peak = 0
    for hits in bins.values():
        for u, X, w, x, weights in hits:
            for t, Y, yword, y, other in hits:
                equal += u == t
                carry, rem = divmod(X - Y + Q * (mu * u // L - mu * t // L), M)
                assert not rem and (carry - y[0] + x[0]) % Q == 0
                assert abs(M * L * carry - Q * mu * (u - t)) <= (abs(X - Y) + Q) * L
                peak = max(peak, abs(carry - Q * mu * (u - t) // (M * L)))
                if weights != other:
                    continue
                for i, a in enumerate(cuts[:-1]):
                    p = 3 ** weights[i]
                    mask = (1 << a) - 1
                    step = p * carry + constant(yword & mask) - constant(w & mask)
                    assert step % (1 << a) == 0
                    diff = step >> a
                    assert (diff - y[a] + x[a]) % (1 << (n - a)) == 0
                    z = (Q >> a) * mu * (u - t) // (M // p * L)
                    # Here the starting height is zero, and M >= 2^n.
                    assert abs(diff - z) * (1 << a) <= (2 * n + 5) * p
                    checked += 1
    sizes = list(map(len, bins.values()))
    return (
        n,
        v,
        j,
        l,
        h,
        count,
        len(paths(n, v)),
        len(sizes),
        max(sizes),
        sum(t * t for t in sizes),
        equal,
        checked,
        peak,
    )


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(row(*c) for c in CASES)
