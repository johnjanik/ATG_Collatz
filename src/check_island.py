"""Replay the orbit data, check all strip memberships and test the address transfer."""
import csv
import sys
from collections import Counter
from itertools import product
from pathlib import Path
from subprocess import check_output

from island import K, LIMIT, ROOT, SPLIT, recover


def rows(name):
    with open(ROOT / "data" / ("island_"+name+".csv")) as f:
        reader = csv.reader(f)
        next(reader)
        return [tuple(map(int, a)) for a in reader]


def shortcut(n):
    return (3*n+1)//2 if n % 2 else n//2


def delay(n):
    i = 0
    while n != 1:
        i += 1
        n = shortcut(n)
    return i


def verify_starts():
    endpoints = rows("endpoints")
    assert len(set(endpoints)) == len(endpoints) == 88
    starts = rows("starts")
    assert [row[0] for row in starts] == recover(ROOT/"data/island_endpoints.csv")
    fragment = (ROOT/"output/island-crossing.html").read_text()
    seeds = fragment.split("const starts = [", 1)[1].split("];", 1)[0]
    assert list(map(int, seeds.split(","))) == [r[0] for r in starts]
    assert len(starts) == 140 and starts[0][0] == 12235060455
    assert len({r[2] for r in starts}) == 57
    actual = set()
    cells = Counter()
    delays = {}
    for n, odd, first, visits, e, o, peak, low in starts:
        # Work a division at a time, inserting the intermediate even
        # state on each odd shortcut. Tabulate before executing a step.
        x, w, count, hi, lo = n, 0, 0, n, n
        for i in range(e):
            assert x > 1
            if i == SPLIT:
                u = n >> SPLIT
                actual.add((w, x-u*3**w, u))
            if i == K:
                assert (w, x) == (odd, first)
            if i == K-1 and n == 12235060455:
                assert (w, x) == (441, 23)
            if i <= 74:
                lo = min(lo, x)
            if i >= K:
                cells[i, w, x % 2] += 1
                count += 1
            if x % 2:
                x = 3*x+1
                hi = max(hi, x)
                w += 1
                if i == K-1 and n == 12235060455:
                    assert (w, x) == (442, 70)
                if i >= K:
                    cells[i, w, 0] += 1
                    count += 1
            x //= 2
        assert (x, w, count, hi, lo) == (1, o, visits, peak, low)
        assert 1248*low > 100*n
        delays[n] = e
    assert actual == set(endpoints)
    assert max((e, n) for n, e in delays.items()) == (767, 75128138247)
    assert 2**36 < LIMIT < 2**37
    points = sorted({(i, j) for i, j, _ in cells})
    assert len(points) == 251 and cells.total() == 3233
    assert rows("cells") == [(i-K, j, i, j, cells[i, j, 0], cells[i, j, 1])
                             for i, j in points]
    assert sorted(j for i, j in points if i == 729) == list(range(438, 449))
    assert max(j for i, j in points) == 461
    scales = rows("scales")
    assert [r[0] for r in scales] == list(range(K, 768))
    assert scales[0] == (729, 460, 140, 3233, 251, 161, 87, 3)
    for k, b, cnt, total, area, mixed, even, odd in scales:
        assert 3**(2*b-1) < 4**k < 3**(2*b+1)
        assert cnt == sum(t > k for t in delays.values())
        assert total == sum(v for (i, j, _), v in cells.items() if i >= k)
        modes = Counter()
        for i, j in points:
            if i >= k:
                assert -30*k <= k*j-i*b < 0
                modes[cells[i, j, 0] > 0, cells[i, j, 1] > 0] += 1
        assert (area, mixed, even, odd) == (modes.total(), modes[True, True],
                                            modes[True, False], modes[False, True])
    print("Verified 140 complete trajectories, 3,233 visits, 251 cells and 39 scales.")


def verify_scan():
    """Directly traverse every small start, on both sides of each threshold."""
    for limit, split, level, bits in [(443, 5, 20, 0), (4001, 8, 88, 3),
                                      (67007, 12, 119, 6), (152087, 16, 161, 18)]:
        got = check_output([ROOT/"build/island_scan", *map(str, (limit, split, level, bits))],
                           text=True)
        table = list(csv.reader(got.splitlines()))
        edges = {tuple(map(int, row)) for row in table[1:]}
        hits = {n for n in range(1, limit+1) if delay(n) > level}
        found = set()
        for n in range(1, limit+1):
            x, w = n, 0
            for _ in range(split):
                w += x % 2
                x = shortcut(x)
            u = n >> split
            if (w, x-u*3**w, u) in edges:
                found.add(n)
        assert hits and hits == found
    print("Matched four scans with literal stopping times.")


def verify_addresses():
    """Arbitrary tolerated errors are transferred to true survivors."""
    seen = 0
    for m in range(3, 10):
        q = 2**m
        for credit in range(1, 4):
            t = next(i for i in range(10) if 3**i >= 2**(i+credit))
            if t >= 2*m:
                continue
            buckets = {}
            for x in range(q):
                a, w = x, 0
                for j in range(1, 2*m+1):
                    w += a % 2
                    a = shortcut(a)
                    if 3**w * 2**credit < 2**j:
                        break
                else:
                    v = (-(x+1)*pow(q*q, -1, 3**t)) % 3**t
                    y = 2**t*((x+1+v*q*q)//3**t)-1
                    seen += 1
                    r = y % (q*q)
                    data = buckets.setdefault(v, set())
                    assert r not in data
                    data.add(r)
                    w = 0
                    for j in range(1, 2*m+1):
                        w += r % 2
                        r = shortcut(r)
                        assert 3**w >= 2**j
                        if j == t:
                            assert r % 2**(2*m-t) == x % 2**(2*m-t)
            assert all(len({y//q for y in residues}) <= 2 for residues in buckets.values())
    assert 93350281*1071 < 10**11
    print("Verified", seen, "prefix insertions and their address ranges.")


def verify_fixed_grid():
    """Construct terminating inputs for both parities of every cell."""
    for k in (2, 3, 9, 27):
        for i, j, parity in product(range(k), range(k), range(2)):
            x = 5 if parity else 10
            e = 0
            for _ in range(j):
                d = next(d for d in range(1, 5) if (x << d) % 9 in (4, 7))
                x = ((x << d)-1)//3
                assert x >= 5 and x % 2 and x % 3
                e += d
            pad = (i-e) % k
            x <<= pad
            assert x*3**(k-1) <= 10*32**(k-1)
            o = 0
            for _ in range(e+pad+j):
                assert x > 1
                o += x % 2
                x = 3*x+1 if x % 2 else x//2
            assert o == j and (e+pad) % k == i and x == (5 if parity else 10)
    print("Verified terminating witnesses of both parities through four fixed grids.")


def verify_strip_cover():
    """Realize the 30 prefixes by binary lifting. Avoid writing their huge terminating extensions."""
    for k, b in [(729, 460), (767, 484)]:
        assert 3**(2*b-1) < 4**k < 3**(2*b+1)
        columns = [set() for _ in range(k)]
        for s in range(1, 31):
            a, end, weight, mul = 0, 0, 0, 1
            for i in range(2*k):
                want = max(0, ((i+1)*b+k-1)//k-s)
                if end % 2 != want-weight:
                    a += 1 << i
                    end += mul
                if end % 2:
                    weight += 1
                    mul *= 3
                end = shortcut(end)
                assert weight == want
            assert end % 3 and weight == 2*b-s
            # Check a positive lift by literal uncompressed steps.
            x = a + (1 << (2*k))
            e = o = visits = 0
            while e < 2*k:
                assert x > 1
                if e >= k:
                    residue = (k*(o % k)-b*(e % k)) % (k*k)
                    if (b-30)*k <= residue < b*k:
                        columns[e-k].add(o % k)
                        visits += 1
                    else:
                        assert s == 1
                if x % 2:
                    o += 1
                    x = 3*x+1
                else:
                    e += 1
                    x //= 2
            assert x == end+mul and o == weight
            assert visits == (k if s == 1 else k+b)
            if s > 1:
                assert 2*visits > e+o
        assert all(len(col) == 30 for col in columns)
    print("Verified 30 genuine prefixes covering each strip at 729 and 767.")


if __name__ == "__main__":
    verify_starts()
    verify_addresses()
    verify_fixed_grid()
    verify_strip_cover()
    if "--compiled" in sys.argv:
        verify_scan()
    if "--second" in sys.argv:
        assert recover(ROOT/"build/island_second.csv", 25) == [r[0] for r in rows("starts")]
        print("The alternative split and jump recover the same 140 starts.")
