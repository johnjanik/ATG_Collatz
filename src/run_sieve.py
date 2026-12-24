"""Run the shared low-bit sieve on all admissible weights with room for nine rows."""

import csv
import subprocess
import sys
from pathlib import Path

from separation import critical_weight, entropy_depth

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["m", "k", "h", "target", "mode", "labels", "level", "survivors"])
    for m in range(1, 115):
        for k in range(critical_weight(m), 636 * m // 1000 + 1):
            h = entropy_depth(m, k)
            if m - h < 4:
                continue
            mode = int(m > 84)
            result = subprocess.check_output(
                [
                    ROOT / "build" / "entropy_sieve",
                    str(m),
                    str(k),
                    str(h),
                    "9",
                    str(mode),
                ],
                text=True,
            )
            rows = list(csv.reader(result.splitlines()))
            if len(rows) != m + 1 or int(rows[-1][-1]):
                raise ValueError(f"Exclusion failed at {m, k}")
            writer.writerows(rows)
