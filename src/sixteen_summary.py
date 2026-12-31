"""Same-start recurrence. All forecast decisions use integer counts."""

import csv
import sys
from collections import Counter
from math import comb
from pathlib import Path

from ten_intersections import read, save

SHELLS = (72, 76, 80)
NWIN = 24
FULL = (1 << NWIN) - 1
GATES = ("free", "active", "both")
PARTS = ("all", "high", "height")


def profiles(folder):
    with (folder / "profiles.csv").open() as f:
        return [tuple(map(int, r)) for r in list(csv.reader(f))[1:]]


def summarize(base, m):
    data = base / str(m)
    pop = read(data / "population.csv")
    k = pop[0]["k"]
    profiles_m = profiles(data)
    out = []
    for part in PARTS:
        group = [
            r
            for r in profiles_m
            if part == "all"
            or (part == "high" and r[3] >= k)
            or (part == "height" and r[4])
        ]
        n = len(group)
        for gate in GATES:
            for pos in range(8):
                masks = Counter(
                    r[8 + pos]
                    & (
                        FULL
                        if gate == "free"
                        else r[5]
                        if gate == "active"
                        else r[5] & r[7]
                    )
                    for r in group
                )
                windows = [0] * NWIN
                counts = [0] * (NWIN + 1)
                for mask, t in masks.items():
                    counts[mask.bit_count()] += t
                    while mask:
                        bit = mask & -mask
                        windows[bit.bit_length() - 1] += t
                        mask -= bit
                hits = sum(windows)
                pair = sum(i * (i - 1) // 2 * a for i, a in enumerate(counts))
                ref = (hits * hits - sum(z * z for z in windows)) // 2
                assert hits == sum(j * c for j, c in enumerate(counts))
                # Coefficients of product of the 24 Bernoulli pgfs, denominator n^24.
                polynomial = [1]
                for a in windows:
                    polynomial = [
                        (n - a) * v + a * u
                        for v, u in zip(polynomial + [0], [0] + polynomial, strict=True)
                    ]
                assert sum(polynomial) == n**NWIN
                assert (
                    sum(comb(i, 2) * p for i, p in enumerate(polynomial)) == ref * n**22
                )
                out.append(
                    dict(
                        m=m,
                        part=part,
                        gate=gate,
                        threshold=100 if pos >= 4 else 100000,
                        type=pos % 4,
                        rows=n,
                        hits=hits,
                        pairs=pair,
                        reference_numerator=ref,
                        pair_ratio=format(n * pair / ref, ".10g") if ref else "",
                        tail=sum(counts[16:]),
                        max=max((i for i, x in enumerate(counts) if x), default=-1),
                        independent_tail_rows=format(
                            sum(polynomial[16:]) / n**23, ".10g"
                        )
                        if n
                        else "",
                        **{f"w{j}": c for j, c in enumerate(windows)},
                        **{f"n{j}": c for j, c in enumerate(counts)},
                    )
                )
    return out


def forecasts(table):
    index = {
        (r["m"], r["part"], r["gate"], r["threshold"], r["type"]): r for r in table
    }

    def get(c, m=80, part="all", gate="free", threshold=100000):
        return index[m, part, gate, threshold, c]

    def conjunction(values):
        return False if False in values else None if None in values else True

    a = get(1, gate="active")
    h = get(1, part="high", gate="active")
    u = get(1)
    v = get(1, threshold=100)
    b = a["reference_numerator"]
    results = [
        all(
            get(1, m)["hits"] > max(get(0, m)["hits"], get(3, m)["hits"])
            and not get(2, m)["hits"]
            for m in SHELLS
        ),
        any(get(c)["tail"] for c in range(4)),
        all(not get(c, m, gate="both")["tail"] for m in SHELLS for c in range(4)),
        conjunction(
            [
                2 * a["hits"] < u["hits"] if u["hits"] else None,
                h["hits"] * a["rows"] > a["hits"] * h["rows"]
                if h["rows"] * a["rows"]
                else None,
            ]
        ),
        4 * a["rows"] * a["pairs"] >= 5 * b if b else None,
        2 * v["tail"] <= u["tail"] if u["tail"] else None,
    ]
    return [
        {
            "forecast": j,
            "outcome": {True: "pass", False: "fail", None: "inconclusive"}[x],
        }
        for j, x in enumerate(results, 1)
    ]


def run(root):
    table = [x for m in SHELLS for x in summarize(root, m)]
    save(root / "distribution.csv", table)
    results = forecasts(table)
    save(root / "forecasts.csv", results)
    print(results)
    for x in table:
        if x["part"] == "all" and (x["threshold"] == 100000 or x["type"] == 1):
            print(*list(x.values())[:13])


if __name__ == "__main__":
    run(Path(sys.argv[1]))
