"""Group first-wrap primary visits by their exact terminal integer."""

import csv
import sys
from collections import Counter
from pathlib import Path

from island import ROOT, in_strip, numerator, path, recover


def generate(folder):
    starts = recover(ROOT / "data/island_endpoints.csv")
    with (folder / "suffix_cells.csv").open("w") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(["k", "terminal", "divisions", "odd_steps", "starts"])
        for k in (729, 731, 740):
            b = numerator(k)
            groups = Counter()
            for n in starts:
                prev = -1
                for e, w, y in path(n):
                    # Keep only the first record made at each division count.
                    if e != prev and k <= e < 2 * k and in_strip(k, b, e, w):
                        groups[y, e, w] += 1
                    prev = e
            for key in sorted(groups):
                out.writerow([k, *key, groups[key]])


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
