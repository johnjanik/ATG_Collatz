"""Compare regenerated data with the checked-in tables, allowing last-digit rounding."""

import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

for file in ("address_counts.csv", "window_counts.csv"):
    with (
        (ROOT / "data" / file).open() as expected,
        (ROOT / "build" / file).open() as actual,
    ):
        want = list(csv.reader(expected))
        got = list(csv.reader(actual))
    if len(want) != len(got) or want[0] != got[0]:
        raise ValueError(f"{file} has different shape or headings")
    for row_no, (left, right) in enumerate(zip(want[1:], got[1:]), 2):
        if len(left) != len(right):
            raise ValueError(f"{file} row {row_no} has a different width")
        for name, a, b in zip(want[0], left, right):
            if name in {"mean", "max_over_mean", "normalized_32_root"}:
                match = math.isclose(float(a), float(b), rel_tol=2e-10)
            else:
                match = int(a) == int(b)
            if not match:
                raise ValueError(f"{file} row {row_no} column {name}: {a} != {b}")
    print(f"{file} reproduced ({len(want) - 1} rows)")
