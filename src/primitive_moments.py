"""Integer enclosures for Fourier moments on the units modulo 3^r."""

import csv
import sys
from fractions import Fraction

SCALE = 1 << 64
STEPS = 55
TILTS = {4: Fraction(319, 500), 6: Fraction(6361, 10000)}
HEADER = [
    "r",
    "q",
    "tau_times_10000",
    "mass",
    "primitive_numerator",
    "error_numerator",
    "denominator",
]


def next_trit(previous, tilt, steps=STEPS):
    """Lower distribution for the reversed sum. All weights are scaled integers."""
    a, b = tilt.numerator, tilt.denominator
    n = 3 * len(previous)
    # Y = (1+3Y_previous)/2 on a success and Y'/2 otherwise.
    doubled = [2 * j % n for j in range(n)]
    add = [a * previous[x // 3] if x % 3 == 1 else 0 for x in doubled]
    weights = [0] * n
    for _ in range(steps):
        weights = [(s + (b - a) * weights[x]) // b for s, x in zip(add, doubled)]
    return weights


def convolution(f, g):
    """Cyclic convolution via integer multiplication with no carries."""
    assert len(f) == len(g)
    width = ((sum(f) * sum(g)).bit_length() + 7) // 8
    assert width >= 1
    n = len(f)

    def pack(row):
        return int.from_bytes(
            b"".join(x.to_bytes(width, "little") for x in row), "little"
        )

    a = pack(f)
    prod = (a * (a if f is g else pack(g))).to_bytes(2 * n * width, "little")
    result = [0] * n
    for i in range(2 * n - 1):
        result[i % n] += int.from_bytes(prod[i * width : (i + 1) * width], "little")
    assert sum(result) == sum(f) * sum(g)
    return result


def primitive(half):
    """Parseval at consecutive moduli using the same, possibly deficient, law."""
    n = len(half)
    l = n // 3
    return n * sum(x * x for x in half) - l * sum(
        (half[i] + half[i + l] + half[i + 2 * l]) ** 2 for i in range(l)
    )


def rows(depth=10):
    masses = {q: [SCALE] for q in TILTS}
    for r in range(1, depth + 1):
        for q, tilt in TILTS.items():
            weights = masses[q] = next_trit(masses[q], tilt)
            mass = sum(weights)
            assert 0 < mass <= SCALE
            half = weights
            for _ in range(q // 2 - 1):
                half = convolution(weights, half)
            # Each Fourier coefficient changes by at most the missing mass.
            error = (2 * 3 ** (r - 1)) * q * (SCALE - mass) * SCALE ** (q - 1)
            yield [r, q, int(10000 * tilt), mass, primitive(half), error, SCALE**q]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows())
