"""Cardinality bound on the Collatz shift tensor, for all weights up to m=365."""

import csv
import sys


def method(m, a, b):
    # First sufficient test in the order used in the note.
    if a**32 * b < 1 << (30 * m):
        return "moment"
    if a**48 < 1 << (44 * m):
        return "wire"
    if a ** (48 * 95) * b**96 < 1 << (45 * 95 * m):
        return "power"
    return "unresolved"


def counts(last=365):
    need = [0]
    for i in range(1, 2 * last + 1):
        w = need[-1]
        need.append(w + (3**w < 1 << i))
    # Forward counts through each prefix, followed by a backward count
    # of allowable suffixes at every admissible first-block weight.
    prefix = [1]
    for m in range(1, last + 1):
        prev = [0] + prefix + [0]
        prefix = [0 if k < need[m] else prev[k] + prev[k + 1] for k in range(m + 1)]
        if need[m] > 636 * m // 1000:
            continue
        suffix = [int(w >= need[2 * m]) for w in range(2 * m + 1)]
        for j in range(2 * m - 1, m - 1, -1):
            suffix = [
                0 if w < need[j] else suffix[w] + suffix[w + 1] for w in range(j + 1)
            ]
        for k in range(need[m], 636 * m // 1000 + 1):
            a, b = prefix[k], suffix[k]
            yield m, k, a, b, method(m, a, b)


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["m", "k", "starts", "Y", "certified_by"])
    writer.writerows(counts())
