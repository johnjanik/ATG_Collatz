"""Power-table seeds and primitive fourth and sixth sums for the link argument."""

import csv
import sys
from fractions import Fraction as F
from subprocess import PIPE, Popen

from trit_certificate import ROOT, root_pair

DEPTH, STORED = 23, 17
TILT = F(1295, 2048)
WIDTH = 1 << 13
SIXTH_DEPTH = 17
NUMERATORS = range(1292, 1304)


def seed(r):
    return (r, *(v for i in range(3) for v in root_pair(F(WIDTH**i % 3**r, 3**r))))


def rows(depth=DEPTH, stored=STORED, sixth=None):
    seeds = [seed(r) for r in range(1, depth + 1)]
    cmd = [
        ROOT / "build" / ("link_orbit" if sixth is None else "link_sixth"),
        str(stored),
        str(depth),
    ]
    if sixth is not None:
        cmd.append(str(sixth))
    with Popen(
        cmd,
        stdin=PIPE,
        stdout=PIPE,
        text=True,
    ) as proc:
        proc.stdin.write("".join(" ".join(map(str, s)) + "\n" for s in seeds))
        proc.stdin.close()
        for s, row in zip(seeds, csv.reader(proc.stdout), strict=True):
            r, num = map(int, row)
            assert r == s[0]
            yield (*s, num)
        assert proc.wait() == 0


if __name__ == "__main__":
    w = csv.writer(sys.stdout, lineterminator="\n")
    if "--sixth" in sys.argv:
        w.writerow(["tilt_numerator", "depth", "sixth_numerator"])
        for u in NUMERATORS:
            w.writerows((u, row[0], row[-1]) for row in rows(SIXTH_DEPTH, 12, u))
    else:
        w.writerow(
            ["r", "lo_x", "lo_y", "mid_x", "mid_y", "hi_x", "hi_y", "fourth_numerator"]
        )
        w.writerows(rows())
