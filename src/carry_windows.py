"""Signed ternary comparisons on the full k=33 reduced-depth graph."""

import csv
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
import sys

from divisor_lists import compatible, layers, masks

WINDOWS = ("digits", "runs", "start_1", "stop_1", "start_2", "stop_2",
           "hits", "probability_ppb", "sum_failure_ppb")
STEPS = ("start", "digit", "entry", "carry", "sign", "cancel", "reinforce",
         "mass_ppb", "failure_ppb", "upper_ppb", "cancel_ppb", "reinforce_ppb")
N = 17
UNIT = 10**9


def paths():
    """Each digit is computed from two chronological parity words at a witness."""
    lines = layers()
    faces = masks(lines)
    odd = {u: [j+11 for j in reversed(range(13)) if u >> j & 1] for u in lines}
    answer = {}
    for u in sorted(lines):
        seq = []
        for v in sorted(lines):
            if u == v or not faces[u] & faces[v] or not compatible(lines[u], lines[v]):
                continue
            diff = lines[v][0]-lines[u][0]
            sign = 1 if diff > 0 else -1
            path = []
            h = 0
            for j in range(N):
                if j < 9:
                    a, b = odd[u][j], odd[v][j]
                    term = sign*((1 << b)-(1 << a))
                    forbidden = (h-sign*(-1)**a) % 3
                else:
                    # All remaining positions are common, so O=0 is known.
                    term = 0
                    forbidden = None
                digit = (h+term) % 3
                assert forbidden != digit
                path.append((h % 3, term % 3, digit, forbidden))
                h = (h+term-digit)//3
            assert sum(d*3**i for i, (_, _, d, _) in enumerate(path)) == (
                2**56*abs(diff)//27 % 3**N)
            seq.append(path)
        if seq:
            answer[u] = seq
    assert len(answer) == 38 and sum(map(len, answer.values())) == 1014
    return answer


def interval(lo, hi):
    return (1 << hi)-(1 << lo)


def best_windows(paths_by_key):
    # Histogram of mismatch sets. Subset summation evaluates every erasure.
    common = lcm(*(len(row) for row in paths_by_key.values()))
    raw, mass = [0]*(1 << N), [0]*(1 << N)
    for row in paths_by_key.values():
        for a, b in product(row, repeat=2):
            mask = sum(1 << j for j in range(N) if a[j][2] != b[j][2])
            raw[mask] += 1
            mass[mask] += common//len(row)
    for j in range(N):
        bit = 1 << j
        for mask in range(1 << N):
            if mask & bit:
                raw[mask] += raw[mask-bit]
                mass[mask] += mass[mask-bit]
    assert mass[-1] == 1014*common
    # Compare the terminal prefix, the best single interval and the best
    # union of up to two intervals. Break all ties lexicographically.
    best = {}

    def insert(mode, a, b, c=0, d=0):
        mask = interval(a, b) | interval(c, d)
        key = (mask.bit_count(), mode)
        score = (-mass[~mask], a, b, c, d, mask)
        best[key] = min(best.get(key, score), score)

    for a, b in combinations(range(N+1), 2):
        if a == 0:
            insert(0, a, b)
        insert(1, a, b)
        insert(2, a, b)
    for a, b, c, d in combinations(range(N+1), 4):
        insert(2, a, b, c, d)
    for (width, mode), (neg, a, b, c, d, mask) in sorted(best.items()):
        cumulative, past = F(0), 0
        for j in range(N):
            if mask >> j & 1:
                new = past | (1 << j)
                cumulative += 1-F(mass[~new], mass[~past])
                past = new
        yield (width, mode, a+16, b+16, c+16 if d else 0, d+16 if d else 0,
               raw[~mask], round(F(-neg*UNIT, mass[-1])), round(cumulative*UNIT))


def upper(row, j):
    """Conditional disagreement bound when each draw excludes one digit."""
    if j >= 9:
        freq = Counter(p[j][0] for p in row)
        return 1-F(sum(n*n for n in freq.values()), len(row)**2)
    cap = 1-F(max(Counter(p[j][3] for p in row).values()), len(row))
    x = min(cap, F(1, 3))
    return 1-x*x-(1-x)**2/2


def steps(seq):
    for start in range(N):
        groups = [(row, len(row)) for row in seq.values()]
        for j in range(start, N):
            raw, mass = [0]*5, [F(0)]*5
            following, bound = [], F(0)
            for group, degree in groups:
                cols = [[], [], []]
                for path in group:
                    cols[path[j][2]].append(path)
                following.extend((col, degree) for col in cols if col)
                cnt = [len(group)**2, 0, 0, 0, 0]
                for a, b in product(group, repeat=2):
                    h, o, d, _ = a[j]
                    k, p, e, _ = b[j]
                    if h != k or o != p:
                        cnt[1 if o == p else 2 if h == k else 3 if d == e else 4] += 1
                for i, n in enumerate(cnt):
                    raw[i] += n
                    mass[i] += F(n, degree*1014)
                bound += upper(group, j)*F(cnt[0], degree*1014)
            groups = following
            failure = sum(mass[i] for i in (1, 2, 4))
            assert 0 <= failure <= bound <= F(2, 3)*mass[0]
            probs = (mass[0], *(x/mass[0] for x in (failure, bound, mass[3], mass[4])))
            yield start+16, j+16, *raw, *(round(x*UNIT) for x in probs)


if __name__ == "__main__":
    windows, increments = sys.argv[1:]
    seq = paths()
    for target, header, rows in ((windows, WINDOWS, best_windows), (increments, STEPS, steps)):
        with open(target, "w", newline="") as out:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows(seq))
