"""Consecutive odd depths. Replay survivors, original weights and disjoint intervals."""

import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
H = 30_000_000_000
START = 150
MAX_D = 512
DEN = 40  # tolerance = 1/40 and window length floor(M/40)
UNIT = 10**32
THREE = [3**d for d in range(MAX_D + 1)]


def odd_step(z):
    t = 3 * z + 1
    a = (t & -t).bit_length() - 1
    return t >> a, a


def band(d, s):
    # The integer breakpoints, including the tolerance, are checked separately.
    return 146201139 * d <= 100000000 * s <= 156615621 * d


def expand(x, stop=MAX_D):
    """(depth, divisions, endpoint, position of smallest positive-time gain)."""
    s = j = sj = 0
    z = x
    for d in range(1, stop + 1):
        z, a = odd_step(z)
        s += a
        if THREE[d] < 1 << s:
            return
        if not j or THREE[d - j] < 1 << (s - sj):
            j, sj = d, s
        if d >= START:
            yield d, s, z, j, sj
    if stop == MAX_D:
        raise ArithmeticError("increase certified depth")


def replay(x, H, closed=None):
    """Normalized raw weight (rounded down), exact clipped weight and left crossing."""
    terms = {}
    for d, s, z, j, sj in expand(x):
        assert z < THREE[d]
        if closed is not None and 14870110 * d <= 10000000 * s <= 15411556 * d:
            closed[d, s] += 1
        denom = z << s
        num = H * THREE[d]
        if not band(d, s) or denom <= num:
            continue
        # 3H/B and 3H/(BR) have common denominator z*2**s.
        a = 3 * num
        b = (3 * H * THREE[d - j]) << sj
        width = max(0, min(2 * denom, a) - max(denom, b))
        terms[d] = (
            UNIT * num // denom,
            Fraction(width, denom) if width else 0,
            b < 2 * denom <= a,
        )
    return terms


def contribute(depths, sums, eligible, x):
    # Only one entry per origin per depth. Require the very same odd origin
    # on every depth of the window for the persistent part.
    for m in depths:
        n = m // DEN
        if m + n - 1 not in depths:
            continue
        block = [depths.get(d) for d in range(m, m + n)]
        if not all(block):
            continue
        row = sums[m]
        row[0] += 1
        row[1] += sum(t[0] for t in block)
        if x < 3 * H and any(t[1] for t in block):
            eligible[m][x] = (sum(t[1] for t in block) / n, all(t[2] for t in block))


def best_chain(m, eligible):
    # Every origin with positive clipped weight is below 3H <= 10**11.
    # The anchor must cross 3H/2 throughout. The other offsets are fixed.
    best = Fraction(0)
    winner = count = 0
    candidates = 0
    for x, (_, crosses) in eligible.items():
        if not crosses:
            continue
        candidates += 1
        z = x
        mass = Fraction(0)
        used = set()
        for i in range(m + 1):
            if z in eligible:
                assert z not in used
                mass += eligible[z][0]
                used.add(z)
            z, _ = odd_step(z)
        assert 0 < mass < 1
        if mass > best:
            best, winner, count = mass, x, len(used)
    return candidates, winner, count, best


def write_windows(folder, origins):
    every = defaultdict(lambda: [0, 0])
    fixed = defaultdict(lambda: [0, 0])
    eligible = defaultdict(dict)
    closed = Counter()
    for x in origins:
        depths = replay(x, H, closed)
        for d, (w, _, _) in depths.items():
            every[d][0] += 1
            every[d][1] += w
        contribute(depths, fixed, eligible, x)
    with (ROOT / "data/suffix_scan.csv").open() as f:
        expect = {
            (int(r[0]), int(r[1])): int(r[2])
            for r in list(csv.reader(f))[1:]
            if int(r[0]) >= START
        }
    assert dict(closed) == expect
    with (folder / "average_windows.csv").open("w") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(
            [
                "M",
                "length",
                "visits",
                "raw_units",
                "fixed_origins",
                "fixed_units",
                "crossing_origins",
                "best_origin",
                "contributors",
                "deficit_units",
            ]
        )
        for m in range(START, max(every) + 2):
            n = m // DEN
            v = sum(every[d][0] for d in range(m, m + n))
            total = sum(every[d][1] for d in range(m, m + n))
            k, t = fixed[m]
            a, x, r, c = best_chain(m, eligible[m])
            out.writerow([m, n, v, total // n, k, t // n, a, x, r, (1 - c) * UNIT // 1])


def save_seeds(folder):
    with (folder / "survivors.csv").open() as f:
        seeds = sorted(tuple(map(int, row)) for row in list(csv.reader(f))[1:])
    assert len(seeds) == len({x for x, _, _ in seeds}) == 64285
    for x, s, y in seeds:
        assert next(expand(x, START))[1:3] == (s, y)
    origins = [x for x, _, _ in seeds]
    with (folder / "average_origins.csv").open("w") as f:
        f.write("origin\n")
        f.writelines(f"{x}\n" for x in origins)
    return origins


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    write_windows(folder, save_seeds(folder))
