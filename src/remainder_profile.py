"""Common-remainder counts. Use Python integers for the ninth powers."""

import csv
import sys
from collections import Counter, defaultdict
from functools import cache
from pathlib import Path
from subprocess import check_output

from separation import entropy_depth

ROOT = Path(__file__).resolve().parents[1]
BRANCH_CASES = [(8, 6), (12, 8), (14, 11), (19, 12), (30, 19)]
CUT_CASES = [(12, 8), (14, 12), (17, 11), (19, 12)]


def branches(m, k):
    h = entropy_depth(m, k)
    data = check_output(
        [ROOT / "build" / "remainder_moments", str(m), str(k), str(h)], text=True
    )
    it = csv.reader(data.splitlines())
    n, v, rows = map(int, next(it))
    grouped = defaultdict(list)
    for line in it:
        i, a, b, f = map(int, line)
        grouped[i].append((a, b, f))
    for i in range(n + 1):
        height = 1 << (n - i)
        used = sum(f for _, _, f in grouped[i])
        assert sum((a + b) * f for a, b, f in grouped[i]) == rows * (2 * v + 1)
        powers = [0] * 5
        powers[0] = ((1 << i) - used) * height**9
        for a, b, f in grouped[i]:
            for j in range(5 if i < n else 1):
                powers[j] += f * (height + a + b) ** (9 - 2 * j) * (a - b) ** (2 * j)
        yield (
            m,
            k,
            h,
            n,
            v,
            rows,
            i,
            used,
            max(a + b for a, b, _ in grouped[i]),
            *powers,
        )


def measure(endpoints, h):
    hist = Counter(t % (1 << h) for t in endpoints)
    return len(endpoints), max(hist.values()), sum(v**9 for v in hist.values())


def cuts(m, k):
    h = entropy_depth(m, k)
    q = 1 << m

    @cache
    def tails(i, w):
        if 3**w < (1 << i) or w > k or k - w > m - i:
            return frozenset()
        if i == m:
            return frozenset([0])
        values = {2 * z for z in tails(i + 1, w)}
        if w < k:
            values.update(2 * z + 3 ** (k - w - 1) for z in tails(i + 1, w + 1))
        return frozenset(values)

    # A pair is the current state and prefix weight on an actual input.
    # Multiplicity of the same pair has no effect on the sets being measured.
    states = {(x, 0) for x in range(q)}
    for i in range(m + 1):
        scale = 1 << (m - i)
        intervals = set()
        ternary = set()
        bands = set()
        exact = set()
        profiles = {}
        for w in {w for _, w in states}:
            ss = tails(i, w)
            R = 3 ** (k - w)
            profiles[w] = (
                R,
                min(ss),
                max(ss),
                {z % R for z in ss},
                {(z % R, z // (R * (m + 1))) for z in ss},
                ss,
            )
        nxt = set()
        for y, w in states:
            R, lo, hi, mods, blocks, ss = profiles[w]
            start = y * R
            for t in range(
                (start + lo + scale - 1) // scale, (start + hi) // scale + 1
            ):
                if t % 3 == 0:
                    continue
                z = t * scale - start
                row = t % q
                intervals.add(row)
                if z % R in mods:
                    ternary.add(row)
                if (z % R, z // (R * (m + 1))) in blocks:
                    bands.add(row)
                if z in ss:
                    exact.add(row)
            if i != m:
                w2 = w + (y & 1)
                if tails(i + 1, w2):
                    nxt.add(((3 * y + 1) // 2 if y & 1 else y // 2, w2))
        assert exact <= bands <= ternary <= intervals
        yield (
            m,
            k,
            h,
            i,
            *(
                v
                for group in (intervals, ternary, bands, exact)
                for v in measure(group, h)
            ),
        )
        states = nxt


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if sys.argv[1:] == ["branches"]:
        writer.writerow(
            [
                "m",
                "k",
                "h",
                "n",
                "V",
                "rows",
                "level",
                "occupied",
                "peak",
                "p0",
                "p2",
                "p4",
                "p6",
                "p8",
            ]
        )
        for pair in BRANCH_CASES:
            writer.writerows(branches(*pair))
    elif sys.argv[1:] == ["cuts"]:
        writer.writerow(
            [
                "m",
                "k",
                "h",
                "cut",
                *(
                    f"{name}_{stat}"
                    for name in ("interval", "ternary", "band", "exact")
                    for stat in ("rows", "peak", "T9")
                ),
            ]
        )
        for pair in CUT_CASES:
            writer.writerows(cuts(*pair))
    else:
        raise SystemExit("Use branches or cuts")
