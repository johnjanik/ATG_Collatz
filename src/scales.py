"""Exact scale intervals for marked Collatz starts. No grid in H is used."""

import csv
import sys
from dataclasses import dataclass
from fractions import Fraction as F
from pathlib import Path

from average import expand, odd_step
from precision import lift, sample

ROOT = Path(__file__).resolve().parents[1]
Y = 16_000_000_000
LOW, HIGH = 3*Y//2, 3*Y  # h = 3H/2
UNIT = 1 << 64
DEPTHS = range(150, 351, 25)
DENS = (50, 100)


@dataclass(frozen=True)
class Node:
    x: int
    delay: int
    target: int
    left: tuple
    right: tuple

    def domain(self):
        return max(LOW, self.left[-1]), min(HIGH, self.right[0])


def graphs():
    # The depth-150 list contains every possible vertex since x < 6Y.
    tables = {(m, den): {} for m in DEPTHS for den in DENS}
    with (ROOT / "data/average_origins.csv").open() as src:
        for row in csv.DictReader(src):
            x = int(row["origin"])
            if x >= 6*Y:
                break
            path = list(expand(x))
            for m in DEPTHS:
                if m > 149+len(path):
                    break
                _, _, _, j, sj = path[m-150]
                target = path[j-150][2] if j >= 150 else None
                ratio = F(3**j, 2**sj)
                for den in DENS:
                    n = m//den
                    block = path[m-150:m-150+n]
                    if len(block) != n:
                        continue
                    # The enclosures of check_suffix.py select the same integers.
                    if not all((14870109*den-10**7)*d <= 10**7*den*s
                               <= (15411567*den+10**7)*d and z < 3**d
                               for d, s, z, _, _ in block):
                        continue
                    assert all(t[3] == j and t[4] == sj for t in block)
                    left = tuple(F(z << s, 3**d) for d, s, z, _, _ in block)
                    if left[0] >= 6*Y:
                        continue
                    if target is None:
                        target = x
                        for _ in range(j):
                            target = odd_step(target)[0]
                    tables[m, den][x] = Node(x, j, target, left, tuple(b*ratio for b in left))
    return tables


def suffixes(v, nodes, m):
    z = v.x
    out = []
    for _ in range(m):
        z = odd_step(z)[0]
        if z in nodes:
            out.append(nodes[z])
    return out


def right_cut(v, later, threshold, lo, hi):
    """First h with mean loss >= threshold, clipped to [lo,hi]."""
    n = len(v.left)
    slope = sum(2/c for c in v.right)
    count = -n
    events = []
    for w in later:
        for b, c in zip(w.left, w.right):
            if b < 2*hi:
                events.append((b/2, -1))
            if c < 2*hi:
                events.append((c/2, 1))
    # n times loss is slope*h + count between consecutive events.
    for h, sign in sorted(events) + [(hi, 0)]:
        if h > lo and slope*h + count >= threshold*n:
            if slope*lo + count >= threshold*n:
                return lo
            assert slope > 0
            return (threshold*n-count)/slope
        slope += sign/h
        count -= sign
    return hi


def merge(intervals):
    result = []
    for a, b in sorted(intervals):
        if b <= a:
            continue
        if not result or result[-1][1] < a:
            result.append([a, b])
        elif b > result[-1][1]:
            result[-1][1] = b
    return result


def length(intervals):
    """Return enclosing integer multiples of 2^-64 in H coordinates."""
    lower = upper = 0
    for a, b in merge(intervals):
        scaled = (b-a)*F(2*UNIT, 3)
        lower += scaled.numerator//scaled.denominator
        upper += -(-scaled.numerator//scaled.denominator)
    return lower, upper


def components(nodes, threshold):
    # Strict increase of x permits a single decreasing pass.
    exits = {}
    minima = {}
    for x in sorted(nodes, reverse=True):
        v = nodes[x]
        assert v.target > x
        sink = exits[x] = exits.get(v.target, x)
        minima[sink] = min(minima.get(sink, v.left[-1]), v.left[-1])
    result = []
    for sink, a in minima.items():
        caps = nodes[sink].right
        cap = len(caps)/sum(1/c for c in caps)
        result.append((max(LOW, a), min(HIGH, cap*(1+threshold)/2)))
    return result


def analyze(m, den, nodes, inspect=None):
    assert m % 25 == 0
    threshold = F(1, 2**(m//25))
    candidates = []
    bad = []
    for v in nodes.values():
        lo, hi = v.domain()
        if lo >= hi:
            continue
        candidates.append((lo, hi))
        later = suffixes(v, nodes, m)
        cut = right_cut(v, later, threshold, lo, hi)
        assert lo <= cut <= hi
        if inspect is not None:
            inspect(v, nodes, later, m, threshold, lo, hi, cut)
        if lo < cut:
            bad.append((lo, cut))
    forest = components(nodes, threshold)
    a, b = length(bad)
    u, w = length(forest)
    return dict(Y=Y, M=m, tolerance_den=den, run=m//den, vertices=len(nodes),
                edges=len(nodes)-len(forest), components=len(forest),
                contributing_components=sum(left < right for left, right in forest),
                crossings=len(candidates), bad_intervals=len(bad), union_pieces=len(merge(bad)),
                crossing_units=length(candidates)[0], bad_lower=a, bad_upper=b,
                forest_lower=u, forest_upper=w)


def covered_band():
    """Certify every scale in [2^(R-2), 2^(R-1)] by a short list of anchors."""
    m, M = 1031, 2100
    R, k, n = 3*(m+14), M-10, M//500
    assert (R, k, n) == (3135, 2090, 4)
    base = 1 << (R-2)
    # Closed intervals 1.01 x <= h <= 1.12 x. For the last interval
    # 1.12*2=2.24 < (9/8)^7. Choose a subcover by furthest right end.
    candidates = []
    for index in range(256):
        x, y, _ = lift(sample(m, index))
        if 112*x < 150*base or 101*x > 300*base:
            continue
        times = []
        for i in range(61):
            if y % 2:
                times.append((R+i, y))
                y = 3*y+1
            y >>= 1
        if len(times) < n+22:
            continue
        candidates.append((x, index, times))
    end = 150*base
    selected = []
    while end < 300*base:
        x, idx, times = max(v for v in candidates if 101*v[0] <= end)
        assert 112*x > end
        end = 112*x
        low = min(t for s, t in times[10:10+n+11])
        for d in range(M, M+n):
            for i in range(0, 13, 2):
                s, z = times[d+i-k]
                assert 1488*d <= 1000*(s-3*i//2) <= 1541*d and z < 3**d
        assert low > 8 << (M//25)
        selected.append(dict(stream=idx, x_hex=hex(x), extra_odds=len(times),
                             min_terminal_bits=low.bit_length()))
    print(f"{len(selected)} closed intervals cover the dyadic band at M={M}.")
    return selected


def write(path, rows):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def overview(rows):
    print("M, denominator, active, crossings, positive, pieces, crossing, bad, forest")
    for u in rows:
        print(*(u[k] for k in ("M", "tolerance_den", "vertices", "crossings",
                               "bad_intervals", "union_pieces")),
              *("%.10f" % (u[k]/(UNIT*Y)) for k in ("crossing_units", "bad_lower", "forest_lower")))


if __name__ == "__main__":
    dest = Path(sys.argv[1]) if len(sys.argv) == 2 else ROOT / "build"
    summary = [analyze(m, den, g) for (m, den), g in graphs().items()]
    write(dest/"scale_lengths.csv", summary)
    overview(summary)
    write(dest/"scale_cover.csv", covered_band())
