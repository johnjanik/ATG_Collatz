"""Count possible frequency differences for each of the five block rotations."""

import csv
import sys

from separation import critical_weight, entropy_depth

HEADER = ["m", "k", "h", "J", "b", "block", "weight", "strip", "close"]
TERNARY_LENGTHS = (19, 30, 38, 41, 49, 60, 68, 76)
LENGTHS = (122, 160, 240, 320, 419, 512, 640, 768, 896, 1024)


def short_residues(n, modulus, step, shift, width):
    """Yield x in [0,n) with (step*x+shift) mod modulus < width."""
    if n <= 0 or width <= 0:
        return
    step, shift = step % modulus, shift % modulus
    if width >= modulus:
        yield from range(n)
        return
    if step == 0:
        if shift < width:
            yield from range(n)
        return
    if step * 2 > modulus:
        for x in short_residues(n, modulus, -step, shift + step * (n - 1), width):
            yield n - 1 - x
        return
    # For each quotient y, seek 0 <= step*x + shift - modulus*y < width.
    # The least nonnegative residual is (shift - modulus*y) mod step.
    top = (step * (n - 1) + shift) // modulus
    for y in short_residues(top + 1, step, -modulus, shift, width):
        lo = (modulus * y - shift + step - 1) // step
        hi = (modulus * y - shift + width - 1) // step
        yield from range(max(0, lo), min(n - 1, hi) + 1)


def strip(m, k, h):
    d, q = 3**k, 1 << m
    v = (d + k * d // (3 * q)) >> h
    J = v.bit_length() - 1
    b = J // 4
    i = 5 * b
    width = (d - 1) // v
    diffs = [
        x
        for x in short_residues(1 << i, d, 1 << (m + h - i), width, 2 * width + 1)
        if x
    ]
    return J, b, diffs


def profile(m, k):
    h = entropy_depth(m, k)
    J, b, diffs = strip(m, k, h)
    for block in range(1, 6):
        end = block * b
        mod = 1 << ((6 - block) * b)
        cell = mod >> b
        for weight in range(critical_weight(end), min(end, k) + 1):
            inv = pow(3, -weight, mod)
            residues = ((x * inv) % mod for x in diffs)
            close = sum(min(y, mod - y) < cell for y in residues)
            yield m, k, h, J, b, block, weight, len(diffs), close


def rows():
    for m in LENGTHS:
        for k in sorted({critical_weight(m), 636 * m // 1000}):
            if 3**k >= 1 << m and 1000 * k <= 636 * m:
                yield from profile(m, k)


def ternary_rows():
    for m in TERNARY_LENGTHS:
        b = m // 5
        k = critical_weight(m)
        assert k * 1000 <= 642 * m
        for block in range(1, 6):
            s = (block - 1) * b
            for w in range(critical_weight(s + b), min(s + b, k) + 1):
                modulus = 3**w
                inv = pow(2, -(m + b - s), modulus)
                # Positive differences in one frequency strip, including the upper integer.
                residues = (x * inv % modulus for x in range(1, (1 << b) + 1))
                close = sum(min(y, modulus - y) * (1 << b) < modulus for y in residues)
                yield m, k, b, block, w, close


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if sys.argv[1:] == ["binary"]:
        writer.writerow(HEADER)
        writer.writerows(rows())
    elif sys.argv[1:] == ["ternary"]:
        writer.writerow(["m", "k", "b", "block", "weight", "close"])
        writer.writerows(ternary_rows())
    else:
        raise SystemExit("Use binary or ternary")
