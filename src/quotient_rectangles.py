"""Reproduce the exact shell census and the list of candidate sides."""

import argparse
import csv
import subprocess
from pathlib import Path

from joint_selections import DATA, ROOT, inputs

SHELLS = range(10, 37)
COUNTS = DATA / "quotient_rectangles.csv"
SIDES = DATA / "quotient_rectangle_sides.csv"


def scan(shells=SHELLS):
    lines = []
    for line in inputs(shells).splitlines():
        m, tail, rest = line.split(" ", 2)
        base = max(0, int(m) * 9 // 10 - 12)
        lines.append(f"{m} {tail} {base} {rest}")
    return subprocess.run(
        [ROOT / "build" / "quotient_rectangles"],
        input="\n".join(lines) + "\n",
        capture_output=True,
        text=True,
        check=True,
    ).stdout


def parse(raw):
    records = list(csv.reader(raw.splitlines()))
    side_list = sorted(tuple(map(int, r[1:])) for r in records if r[0] == "S")
    counts = sorted(tuple(map(int, r)) for r in records[1:] if r[0] != "S")
    return records[0], counts, side_list


def write(raw):
    header, counts, sides = parse(raw)
    assert {r[0] for r in counts} == set(SHELLS)
    assert len({r[:2] for r in counts}) == len(counts)
    assert len(set(sides)) == len(sides)
    for path, names, records in (
        (COUNTS, header, counts),
        (SIDES, ["m", "n1", "n2"], sides),
    ):
        with path.open("w", newline="") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(names)
            out.writerows(records)
        print(f"{path.name} has {len(records):,} rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, help="reuse a saved scanner run")
    args = parser.parse_args()
    write(args.raw.read_text() if args.raw else scan())
