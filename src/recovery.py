"""Reconstruct first-wrap lows and recoveries in the archived 100 billion search."""

import csv
import sys
from functools import reduce
from itertools import combinations
from pathlib import Path

from island import LIMIT, ROOT, K, in_strip, numerator, path, recover


def generate(folder):
    starts = recover(ROOT / "data/island_endpoints.csv")
    with (folder / "recovery.csv").open("w") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(
            [
                "k",
                "n",
                "low_before_k",
                "first",
                "max_in_strip",
                "visits",
                "peak_position",
                "peak",
                "end_divisions",
                "odd_steps",
            ]
        )
        paths = {n: list(path(n)) for n in starts}
        for k in (K, 731, 740):
            b = numerator(k)
            for n, trace in paths.items():
                hits = [
                    x for e, o, x in trace if k <= e < 2 * k and in_strip(k, b, e, o)
                ]
                if not hits:
                    continue
                low = min(x for e, _, x in trace if e < k)
                peak, position = max((x, e) for e, o, x in trace)
                last, odds, _ = trace[-1]
                table.writerow(
                    [
                        k,
                        n,
                        low,
                        hits[0],
                        max(hits),
                        len(hits),
                        position,
                        peak,
                        last + 1,
                        odds,
                    ]
                )

    coverage(folder, paths)


def coverage(folder, paths):
    # Record the earliest cut witnessing each link among the 729 contributors.
    with (folder / "recovery_witnesses.csv").open("w") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["source", "member", "removed_divisions", "prepended_divisions"])
        links = {}
        for a, trace in paths.items():
            seen = {}
            prev = -1
            for e, _, x in trace:
                if e == prev:
                    continue
                prev = e
                d = 0
                while x <= LIMIT:
                    if x in paths:
                        seen.setdefault(x, (e, d))
                    d += 1
                    x *= 2
            links[a] = set(seen)
            for n, (e, d) in sorted(seen.items()):
                out.writerow([a, n, e, d])

    with (folder / "recovery_covers.csv").open("w") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(
            [
                "k",
                "budget",
                "sources",
                "distinct",
                "maximal",
                "members",
                "cells",
                *[f"source_{i}" for i in range(1, 7)],
            ]
        )
        for k in (K, 731, 740):
            b = numerator(k)
            cells = {
                n: {
                    (e % k, o % k)
                    for e, o, _ in trace
                    if k <= e < 2 * k and in_strip(k, b, e, o)
                }
                for n, trace in paths.items()
            }
            eligible = {n for n in cells if cells[n]}
            total = sorted(set().union(*cells.values()))
            bit = {pos: 1 << i for i, pos in enumerate(total)}
            representative = {}
            for a in sorted(eligible):
                union = set().union(*(cells[n] for n in links[a]))
                representative.setdefault(sum(bit[x] for x in union), a)
            maximal = [
                m
                for m in representative
                if not any(m != x and m & x == m for x in representative)
            ]
            for size in range(1, 7):
                # Break ties by taking the lexicographically last sorted tuple of
                # the smallest representatives of the maximal cell sets.
                count, sources = max(
                    (
                        reduce(int.__or__, subset).bit_count(),
                        tuple(sorted(representative[m] for m in subset)),
                    )
                    for subset in combinations(maximal, size)
                )
                members = set().union(*(links[a] for a in sources)) & eligible
                out.writerow(
                    [
                        k,
                        size,
                        len(eligible),
                        len(representative),
                        len(maximal),
                        len(members),
                        count,
                        *sources,
                        *[0] * (6 - size),
                    ]
                )
                if count == len(total):
                    break


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
