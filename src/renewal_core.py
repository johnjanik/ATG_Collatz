"""Local exact or modular translation tables and their simultaneous degree tests."""

from collections import Counter
from fractions import Fraction


def local_vectors(links, differences, modulus=None):
    """The map from word to link must be injective at the given precision."""

    def project(c):
        return c if modulus is None else c % modulus

    by_link = {project(c): w for w, c in links.items()}
    if len(by_link) != len(links):
        raise ValueError("need a fixed weight and sufficient precision")
    vectors = []
    for w, c in links.items():
        keys = [project(c + t) for t in differences]
        if all(key in by_link for key in keys):
            vectors.append((w, *(by_link[key] for key in keys)))
    return vectors


def peel(vectors, records, relative=False):
    """Yield (vector, slot, record, reverse rank, maximum minimum degree).

    A slot and record label a bucket. In the relative version the size is
    divided by the number of one-word options for that record. Ties use
    the order on vectors and then slot number. Intended for small blocks.
    """
    masses = Counter(records.values())
    keys = {v: tuple((j, records[w]) for j, w in enumerate(v)) for v in vectors}
    remaining = Counter(key for row in keys.values() for key in row)
    best = 0
    while keys:
        value, v, (j, r) = min(
            (Fraction(remaining[key], masses[key[1]] if relative else 1), v, key)
            for v, row in keys.items()
            for key in row
        )
        best = max(best, value)
        yield v, j, r, remaining[j, r], best
        remaining.subtract(keys.pop(v))


def terminal_interval(lift, inv, D, G):
    """Inclusive range for the low label of slot zero, or None on failure."""
    if 2 * G >= D:
        raise ValueError("centered differences require 2G < D")
    if 0 in lift or len(set(lift)) != len(lift):
        return None
    delta = [0] + [(inv * x + D // 2) % D - D // 2 for x in lift]
    lo, hi = -min(delta), G - 1 - max(delta)
    return (lo, hi) if lo <= hi else None
