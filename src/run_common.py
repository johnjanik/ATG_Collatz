"""Regenerate joint remainder profiles, with a control on each case."""

import csv
import subprocess
import sys
from pathlib import Path

from separation import critical_weight, entropy_depth

ROOT = Path(__file__).resolve().parents[1]


def run(m, k, h, target, mode):
    args = [m, k, h, target, mode]
    result = subprocess.check_output(
        [ROOT / "build" / "common_remainder", *map(str, args)], text=True
    )
    return [tuple(map(int, line)) for line in csv.reader(result.splitlines())]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        ["m", "k", "h", "target", "mode", "labels", "level", "visited", "survivors"]
    )
    for m in range(85, 123):
        for k in range(critical_weight(m), 636 * m // 1000 + 1):
            h = entropy_depth(m, k)
            for mode in (1, 2):
                rows = run(m, k, h, 9, mode)
                if len(rows) != m + 1 or rows[-1][-1]:
                    raise ValueError(f"Exclusion failed for {m, k, mode}")
                writer.writerows(rows)
                print(
                    m,
                    k,
                    mode,
                    next(r[6] for r in rows if not r[-1]),
                    sum(r[-1] for r in rows),
                    file=sys.stderr,
                )
