"""From exact shortcut endpoints to the uncompressed display, stopping before 1."""
import csv
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LIMIT = 10**11
SPLIT = 26
K = 729


def inverse(t, w, y, bound):
    """All low inputs at a given depth, weight and shortcut endpoint."""
    if w < 0 or w > t:
        return
    if t == 0:
        if y < bound:
            yield y
        return
    yield from inverse(t-1, w, 2*y, bound)
    if y % 3 == 2:
        yield from inverse(t-1, w-1, (2*y-1)//3, bound)


def recover(path, split=SPLIT, limit=LIMIT):
    starts = []
    with open(path) as f:
        reader = csv.reader(f)
        assert next(reader) == ["weight", "endpoint", "high"]
        for row in reader:
            w, y, u = map(int, row)
            for a in inverse(split, w, y, 1 << split):
                n = a + (u << split)
                if 1 <= n <= limit:
                    starts.append(n)
    assert len(starts) == len(set(starts))
    return sorted(starts)


def path(n):
    e = o = 0
    x = n
    while x != 1:
        yield e, o, x
        if x % 2:
            x, o = 3*x+1, o+1
        else:
            x, e = x//2, e+1
        if e > 2000:
            raise ArithmeticError("orbit exceeded the replay window")


def numerator(k):
    """Nearest integer to k log_3(2), with exact comparison at half integers."""
    lo, hi = 0, k
    while lo < hi:
        mid = (lo+hi)//2
        if 3**(2*mid+1) < 4**k:
            lo = mid+1
        else:
            hi = mid
    return lo


def in_strip(k, b, e, o):
    offset = (k*(o % k)-b*(e % k)) % (k*k)
    return (b-30)*k <= offset < b*k


def write(folder, source):
    starts = recover(source)
    runs = {n: list(path(n)) for n in starts}
    with open(folder/"island_starts.csv", "w") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["n", "first_odd_count", "first_value", "visits",
                      "even_steps", "odd_steps", "peak", "min_through_74"])
        for n, seq in runs.items():
            hits = [(e, o, x) for e, o, x in seq if e >= K]
            e, o, x = hits[0]
            end, w, _ = seq[-1]
            out.writerow([n, o, x, len(hits), end+1, w, max(x for _, _, x in seq),
                          min(x for i, _, x in seq if i <= 74)])
    with open(folder/"island_scales.csv", "w") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["k", "b", "starts", "visits", "cells", "mixed", "even", "odd"])
        for k in range(K, 768):
            b = numerator(k)
            cells = Counter()
            sources = set()
            for n, seq in runs.items():
                for e, o, x in seq:
                    assert in_strip(k, b, e, o) == (e >= k)
                    if e >= k:
                        cells[e % k, o % k, x % 2] += 1
                        sources.add(n)
            positions = sorted({(i, j) for i, j, _ in cells})
            even = sum((i, j, 1) not in cells for i, j in positions)
            odd = sum((i, j, 0) not in cells for i, j in positions)
            out.writerow([k, b, len(sources), cells.total(), len(positions),
                          len(positions)-even-odd, even, odd])
            if k == K:
                with open(folder/"island_cells.csv", "w") as table:
                    writer = csv.writer(table, lineterminator="\n")
                    writer.writerow(["r2", "r3", "E", "O", "even_visits", "odd_visits"])
                    for i, j in positions:
                        writer.writerow([i, j, k+i, j, cells[i, j, 0], cells[i, j, 1]])


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    write(folder, folder/"island_endpoints.csv")
