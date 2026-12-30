"""Extend the exact start-based census and distinguish entrance mergers."""

import argparse
import csv
import subprocess
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import comb
from pathlib import Path

from joint_selections import DATA, ROOT, inputs
from quotient_rectangles import parse

SHELLS = (37, 38)
SIDES = DATA / "entrance_shell_sides.csv"
SHELL_TABLE = DATA / "entrance_shells.csv"
EXAMPLES = DATA / "entrance_witnesses.csv"


def write(path, cols, rows):
    with path.open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(cols.split())
        out.writerows(rows)


def scan(m):
    a, b, rest = inputs([m]).split(" ", 2)
    return subprocess.run(
        [ROOT / "build/quotient_rectangles"],
        input=f"{a} {b} {69 * m // 100} {rest}",
        text=True,
        capture_output=True,
        check=True,
    ).stdout


@lru_cache(None)
def thresholds(m):
    # Integer comparisons, independent of the production scanner.
    return [
        min(
            w
            for w in range(4 * m + 1)
            if 3 ** (50 * w) >= 2 ** (50 * i - (0 if i <= 2 * m else 37 * m))
        )
        for i in range(4 * m + 1)
    ]


def orbit(m, n):
    assert 1 << m <= n < 2 << m
    x, v, w, a, b = n, 0, 0, 0, 0
    checks = thresholds(m)
    for i in range(4 * m):
        if i == 2 * m - 69 * m // 100:
            entrance = x
        if i == 2 * m:
            y = x
        bit = x % 2
        if i < 2 * m:
            v += bit
        else:
            w += bit
            if i % 2:
                b |= bit << (i // 2 - m)
            else:
                a |= bit << (i // 2 - m)
        x = (3 * x + 1 if bit else x) // 2
        assert v + w >= checks[i + 1]
    assert 5 * v < 7 * m and 3 ** (5 * w + 7 * m) >= 2 ** (20 * m)
    key = (v, a.bit_count(), b.bit_count(), (a & b).bit_count())
    return key, (n, entrance, y, x, a, b)


def masks(m, row):
    mask = (1 << m) - 1
    a, b = row[-2:]
    return mask ^ (a | b), a & ~b, b & ~a, a & b


def compare(m, pairs):
    # Check the original count and its partition into 2, 3, 4 distinct
    # entrances. Also count each distinct side of entrances just once.
    groups = defaultdict(list)
    records = []
    results = {c: Counter() for c in ("starts", "two", "three", "four", "support")}
    mask = (1 << m) - 1
    d = 69 * m // 100
    for i, j in pairs:
        k, x = orbit(m, i)
        l, y = orbit(m, j)
        assert i < j and k == l and (x[1] - y[1]) % (1 << d) == 0
        assert (x[1] == y[1]) == (x[2] == y[2])
        groups[k].append((x, y, mask & ~((x[4] ^ y[4]) | (x[5] ^ y[5]))))
    for group in groups.values():
        # A side fixes the suffix. Cross-terminal disjointness already
        # excludes every shared entrance across sides.
        seen = set()
        retained = set()
        for idx, (x, y, _) in enumerate(group):
            key = tuple(sorted((x[1], y[1])))
            if x[1] != y[1] and key not in seen:
                retained.add(idx)
            seen.add(key)
        for (i, (x, y, p)), (j, (z, w, q)) in combinations(enumerate(group), 2):
            if x[3] == z[3] or x[3] == w[3] or y[3] == z[3] or y[3] == w[3]:
                continue
            shared = p & q & ~((x[4] ^ z[4]) | (x[5] ^ z[5]))
            weight = 8 * comb(shared.bit_count(), (m + 19) // 20)
            if not weight:
                continue
            count = 2 + (x[1] != y[1]) + (z[1] != w[1])
            bins = ["starts", {2: "two", 3: "three", 4: "four"}[count]]
            if i in retained and j in retained:
                bins.append("support")
            for c in bins:
                results[c]["tickets"] += weight
                results[c]["live"] += 8
            if (
                len(
                    {
                        ((r[4] ^ s[4]) | (r[5] ^ s[5])).bit_count()
                        for r, s in product((x, y), (z, w))
                    }
                )
                > 1
            ):
                continue
            for c in bins:
                results[c]["trace"] += weight
            if len({(r[4] ^ s[4]).bit_count() for r, s in product((x, y), (z, w))}) > 1:
                continue
            for c in bins:
                results[c]["binary"] += weight
            matrices = {
                tuple((a & b).bit_count() for a, b in product(masks(m, r), masks(m, s)))
                for r, s in product((x, y), (z, w))
            }
            if len(matrices) > 1:
                continue
            for c in bins:
                results[c]["full"] += weight
                results[c]["grids"] += 8
            records.append(
                [
                    m,
                    count,
                    weight,
                    shared.bit_count(),
                    *(row[0] for row in (x, y, z, w)),
                    *(row[1] for row in (x, y, z, w)),
                    *(row[3] for row in (x, y, z, w)),
                ]
            )
    return results, sorted(records)


def produce(raw_dir=None):
    sides, table, examples = [], [], []
    for m in (32,) + SHELLS:
        raw = (raw_dir / f"entrances-{m}.raw").read_text() if raw_dir else scan(m)
        header, counts, sp = parse(raw)
        s = next(dict(zip(header, r)) for r in counts if r[1] == 69 * m // 100)
        if m == 32:
            with (DATA / "quotient_rectangles.csv").open() as f:
                assert s == next(
                    {k: int(v) for k, v in row.items()}
                    for row in csv.DictReader(f)
                    if int(row["m"]) == m and int(row["length"]) == s["length"]
                )
            with (DATA / "quotient_rectangle_sides.csv").open() as f:
                assert sp == [
                    tuple(map(int, r))
                    for r in list(csv.reader(f))[1:]
                    if int(r[0]) == m
                ]
            continue
        assert len(sp) * 2 == s["sides"] and sp == sorted(set(sp))
        sides.extend(sp)
        result, found = compare(m, [(i, j) for _, i, j in sp])
        examples.extend(found)
        for kind, r in result.items():
            fields = ["live", "tickets", "trace", "binary", "full", "grids"]
            if kind == "starts":
                assert all(r[k] == s[k] for k in fields)
            table.append([m, s["N"], s["H"], len(sp), kind, *(r[k] for k in fields)])
            print(table[-1], flush=True)
    write(SIDES, "m n1 n2", sides)
    write(
        SHELL_TABLE,
        "m N H unordered_sides population live tickets trace binary full grids",
        table,
    )
    write(
        EXAMPLES,
        "m distinct tickets common n1 n2 n3 n4 x1 x2 x3 x4 z1 z2 z3 z4",
        examples,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path)
    produce(parser.parse_args().raw_dir)
