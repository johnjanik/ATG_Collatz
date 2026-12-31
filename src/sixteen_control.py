"""Exploratory independent permutations within entrance strata, no simulations."""

import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

from sixteen_summary import NWIN, profiles
from ten_intersections import read, save

SCALE = 10**12


def keys_for_80(base):
    p = read(base / "population.csv")
    rows = profiles(base)
    t = p[0]["t"]
    y = [r["xw"] for r in p]
    for _ in range(t):
        y = [(3 * x + 1) // 2 if x & 1 else x // 2 for x in y]
    jumps = 3 ** (t - 2)
    groups = [[Counter() for j in range(NWIN)] for level in range(4)]
    candidates = []
    steps = [160 * j // NWIN for j in range(NWIN)]
    for r in rows:
        f, v = r[1:3]
        x = y[f] + jumps * v
        u = t - 2
        for _ in range(t, 160):
            if x & 1:
                x = 3 * x + 1
                u += 1
            x >>= 1
        assert u == p[f]["r"]
        j = a = active = 0
        cols = []
        for i in range(160):
            b = x & 1
            if j < NWIN and i == steps[j]:
                if 20 * a >= 11 * i and 20 * (a + b) >= 11 * (i + 1):
                    active |= 1 << j
                    key = (f, a, b)
                    for level in range(4):
                        g = key[:level]
                        rec = groups[level][j]
                        rec[g, -1] += 1
                        for c in (0, 1, 3):
                            rec[g, c] += (r[8 + c] >> j) & 1
                    cols.append((j, key))
                j += 1
            if b:
                x = 3 * x + 1
                a += 1
            x >>= 1
        assert active == r[5] and a == r[3]
        if len(cols) >= 16:
            candidates.append((r, cols))
    return groups, candidates


def control(root):
    groups, candidates = keys_for_80(root / "80")
    out = []
    for level, what in enumerate(("activity", "prefix", "weight", "bit")):
        for c in (0, 1, 3):
            # A full mask can be shuffled as a vector *at one window*.
            # The permutation in each other window is independent.
            counts = defaultdict(int)
            for r, cols in candidates:
                high = r[3] >= 90
                vals = [1]
                den = 1
                for j, key in cols:
                    rec = groups[level][j]
                    n = rec[key[:level], -1]
                    k = rec[key[:level], c]
                    if k:
                        vals = [
                            (n - k) * x + k * y
                            for x, y in zip(vals + [0], [0] + vals, strict=True)
                        ]
                        den *= n
                assert sum(vals) == den
                num = sum(vals[16:])
                floor, rem = divmod(num * SCALE, den)
                obs = int((r[8 + c] & r[5]).bit_count() >= 16)
                for pop in ["all"] + (["high"] if high else []):
                    counts[pop, "lo"] += floor
                    counts[pop, "hi"] += floor + int(rem > 0)
                    counts[pop, "actual"] += obs
                    counts[pop, "eligible"] += 1
            for pop in ["all", "high"]:
                lo, hi = counts[pop, "lo"], counts[pop, "hi"]
                assert hi - lo <= len(candidates)
                out.append(
                    {
                        "part": pop,
                        "type": c,
                        "model": what,
                        "eligible": counts[pop, "eligible"],
                        "actual": counts[pop, "actual"],
                        "lo": lo,
                        "hi": hi,
                        "scale": SCALE,
                        "expected": format(float(Fraction(lo + hi, 2 * SCALE)), ".9g"),
                    }
                )
                print(*out[-1].values(), flush=True)
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    dest = Path(sys.argv[1])
    save(dest / "control.csv", control(dest))
