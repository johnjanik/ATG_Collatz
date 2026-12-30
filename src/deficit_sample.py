"""Uniform complete-prefix batches from the registration at 3042e14."""

import argparse
import csv
import random
import subprocess
from pathlib import Path

import sparse_siblings as prev

ROOT = prev.ROOT
SHELLS = (44, 48, 52, 56, 60)
N = 65536
FIELDS = {
    "flow": ["m", "fold", "u", "i", "a", "even", "odd", "good_even", "good_odd"],
    "sample": [
        "m",
        "fold",
        "r",
        "R",
        "draws",
        "n",
        "high",
        "sumY",
        "sumZ",
        "root",
        "good",
        "odd",
        "occupied",
        "diag",
        "off",
        "off2",
    ],
    "gap": ["m", "fold", "g", "count", "same", "scaled", "squared", "support"],
}


def path(name):
    return ROOT / f"data/recurring_deficits_{name}.csv"


def load(name):
    with path(name).open() as f:
        return [{k: int(v) for k, v in row.items()} for row in csv.DictReader(f)]


def save(name, rows):
    with path(name).open("w") as f:
        output = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        output.writeheader()
        output.writerows(rows)


def population(m):
    a = {0: 1}
    for i in range(1, 3 * m // 4 + 1):
        a = {j: a.get(j, 0) + a.get(j - 1, 0) for j in range(i + 1) if 3**j >= 1 << i}
    return sum(a.values())


def draw(m, fold):
    gen = random.Random(75030000 + 10 * m + fold)
    R = population(m)
    return [gen.randrange(R) for _ in range(N)]


def request(m, fold, ranks):
    return (
        prev.parameters(m).strip()
        + f" {fold} {len(ranks)} "
        + " ".join(map(str, ranks))
        + "\n"
    )


def run(cases, target):
    with target.open("w") as f:
        subprocess.run(
            [ROOT / "build/recurring_deficits"],
            input="".join(request(*x) for x in cases),
            text=True,
            stdout=f,
            check=True,
        )


def read(file):
    out = {k: [] for k in FIELDS}
    with file.open() as f:
        for label, *r in csv.reader(f):
            out[label].append(dict(zip(FIELDS[label], map(int, r), strict=True)))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--from-file", type=Path)
    opts = parser.parse_args()
    file = opts.from_file or ROOT / "build/deficit-draws.csv"
    if not opts.from_file:
        run(((m, i, draw(m, i)) for m in SHELLS for i in (0, 1)), file)
    tables = read(file)
    assert [(v["m"], v["fold"]) for v in tables["sample"]] == [
        (m, i) for m in SHELLS for i in (0, 1)
    ]
    for key, rows in tables.items():
        save(key, rows)
