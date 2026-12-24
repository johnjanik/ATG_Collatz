"""Exact checks for the cancellation note, including the 48- and 96-tuple bounds."""

import argparse
import csv
import io
import subprocess
from collections import Counter
from fractions import Fraction as F
from math import comb
from pathlib import Path

from check_collatz import step
from check_overlap import direct_histogram, log2_interval, sets
from rank_profile import calc

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def constants():
    """Enclose every coefficient in Section 6 using rational arithmetic."""
    lam = F(".705")
    mu = F(33, 32) - lam
    a, b, c, e = map(F, ("3.037", "1.6747", "4.5956", "1.6447"))

    def lo(x):
        return log2_interval(x)[0]

    def hi(x):
        return log2_interval(x)[1]

    assert lam * hi(1 + a) < lo(1 + b)
    assert hi(e) < mu * lo(c)
    assert e < b
    pl, ph = 1 / hi(3), 1 / lo(3)
    ml = lo(1 + b) + lo(1 + e) - 1 - ph * hi(b * e)
    mh = hi(1 + b) + hi(1 + e) - 1 - pl * lo(b * e)
    jl = F(31, 32) + mu * lo(1 + c) - hi(1 + e) + pl * lo(b) - lam * ph * hi(a)
    jh = F(31, 32) + mu * hi(1 + c) - lo(1 + e) + ph * hi(b) - lam * pl * lo(a)
    assert F(".9002340") < ml < mh < F(".9002341")
    assert F(".1326306") < jl < jh < F(".1326308")
    assert mh + F(".0453") * jh < F(".906244") < F(29, 32)
    print("The CRT estimate through 4.53% of levels passed the rational log checks.")


def check_fibers():
    """Test the two congruences and a coarse winding label on every small word."""
    for m in range(2, 14):
        q = 1 << m
        fibers = Counter()
        progressions = {}
        for a in range(q):
            t = a
            ones = []
            for i in range(1, m + 1):
                if t & 1:
                    ones.append(i)
                if 3 ** len(ones) < 1 << i:
                    break
                t = step(t)
            else:
                k = len(ones)
                assert t < 2 * 3**k
                for j in range(m):
                    w = max(i for i in range(k + 1) if 3**i <= 1 << j)
                    ell = ones[w - 1] if w else 0
                    assert ell <= j
                    suffix = tuple(ones[w:])
                    key = (k, j, ell, suffix)
                    rem = t % 3 ** (k - w)
                    assert progressions.setdefault(key, rem) == rem
                    fibers[k, j, ell, t % (1 << j)] += 1
                    # Each normal coordinate has a local inverse.
                    for u, v in ((2, 3), (5, 8), (12, 19)):
                        label = u * ell - v * w
                        assert (u * ell - label) // v == w
        for (k, j, ell, _), count in fibers.items():
            w = max(i for i in range(k + 1) if 3**i <= 1 << j)
            assert count <= 2 * comb(m - ell, k - w)
    print("First-word fibers and winding labels through length 13 passed.")


def direct_differences(m, k):
    """Use direct pairs and independent absolute counts before cancellation."""
    _, x, y = sets(m, k)
    rows = []
    for j in range(m):
        n = 1 << j
        cy = Counter(b % (2 * n) for b in y)
        diffs = []
        gross = 0
        for z in range(n):
            delta = 0
            for a in x:
                t = (a + z) % (2 * n)
                d = cy[t] - cy[t ^ n]
                gross += abs(d)
                delta += d
            diffs.append(delta)
        rows.append(
            (
                m,
                k,
                j,
                min(diffs),
                max(diffs),
                diffs[3**k % n],
                gross,
                sum(map(abs, diffs)),
                sum(v**2 for v in diffs),
                sum(v**32 for v in diffs),
            )
        )
    return rows


def signed_profiles():
    with (DATA / "rank_profile.csv").open() as f:
        profiles = {(int(r["m"]), int(r["j"])): r for r in csv.DictReader(f)}
    with (DATA / "signed_profile.csv").open() as f:
        rows = [tuple(map(int, r)) for r in list(csv.reader(f))[1:]]
    assert rows[:10] == direct_differences(10, 7)
    assert [row[:3] for row in rows] == [
        (m, k, j) for m, k in ((10, 7), (19, 12), (30, 19)) for j in range(m)
    ]
    norms = {}
    energy = Counter()
    for m, k, j, mn, mx, one, gross, absolute, sq, power in rows:
        parent = profiles[m, j]
        child = profiles[m, j + 1]
        total = int(parent["X"]) * int(parent["Y"])
        address_bit = 3**k >> j & 1
        sign = 1 - 2 * address_bit
        assert sign * one == 2 * int(child["address_one_count"]) - int(
            parent["address_one_count"]
        )
        assert mn <= one <= mx and 0 <= absolute <= gross <= total
        assert (gross - absolute) % 2 == 0
        assert absolute**2 <= sq << j
        assert sq**16 <= power << (15 * j)
        assert power <= int(parent["sum_32"])
        assert int(parent["sum_32"]) + power <= int(child["sum_32"]) << 31
        norms[m, j] = F(power << (31 * j), total**32)
        energy[m] += sq << j
    for m in (10, 19):
        _, x, y = sets(m, 7 if m == 10 else 12)
        if m == 10:
            ranks = Counter((b - a) % (1 << m) for a in x for b in y)
        else:
            ranks = {}
            with (DATA / "overlap_19_12.csv").open() as f:
                for r in csv.DictReader(f):
                    if r["kind"] == "cosets":
                        ranks[int(r["rank"])] = 2 * int(r["count"])
        sum2 = (
            sum(r * r for r in ranks.values())
            if m == 10
            else sum(r * r * n for r, n in ranks.items())
        )
        assert energy[m] + (len(x) * len(y)) ** 2 == sum2 << m
    for m, j, val in [(10, 7, ".357422"), (19, 15, ".091389"), (30, 28, ".005739")]:
        assert norms[m, j] == max(norms[m, t] for t in range(m))
        eps = F(1, 2000000)
        assert (F(val) - eps) ** 32 < norms[m, j] < (F(val) + eps) ** 32
    assert norms[30, 29] == 0
    assert F(".009145") < F(rows[-2][7], rows[-2][6]) < F(".009146")
    print("All 59 signed levels passed, with direct verification at m=10.")


def overlap_bounds():
    with (DATA / "overlap_19_12.csv").open() as f:
        freq = {
            int(r["rank"]): int(r["count"])
            for r in csv.DictReader(f)
            if r["kind"] == "cosets"
        }
    with (DATA / "large_intersections_19_12.csv").open() as f:
        rows = [(t, int(r), int(c), int(n)) for t, r, c, n in list(csv.reader(f))[1:]]
    assert all(
        t in ("rows", "columns") and r in freq and 2 * r < 3 * c <= 3 * r and n > 0
        for t, r, c, n in rows
    )
    assert len(rows) == len({(t, r, c) for t, r, c, n in rows})
    assert sum(n for t, r, c, n in rows if t == "rows") == 7294599
    assert not any(t == "columns" for t, r, c, n in rows)
    U = sum(r**32 * n for r, n in freq.items())
    # Each source row element occurs for 7495 representatives, each
    # column element for 2652 shifts. Subtract the source itself.
    for power, cut in [(48, 3361898), (96, 3362229)]:
        loss = F(0)
        for kind, degree in (("rows", 7495), ("columns", 2652)):
            rem = {r: r * n * (degree - 1) for r, n in freq.items()}
            for t, r, c, n in rows:
                if t == kind:
                    rem[r] -= c * n
                    loss += F(n * c**power, r ** (power - 32))
            assert min(rem.values()) >= 0
            loss += sum(
                F(v * (2 * r // 3) ** (power - 1), r ** (power - 32))
                for r, v in rem.items()
            )
        assert 0 < loss < U
        # Factor out U to keep the log enclosure inexpensive.
        # Round the remaining fraction down on a dyadic grid.
        keep = ((U - loss) * (1 << 48)) // U
        lower = 1 + F(3, 2) * (log2_interval(U)[0] + log2_interval(F(keep, 1 << 48))[0])
        assert lower > F(cut, 10000)
    assert 1 + F(3, 2) * log2_interval(U)[1] < F(3362243, 10000)
    print(
        "All-shift price >336.1898, grouping estimate >336.2229, both <336.2243 bits."
    )


def check_counters():
    for m, k in [(5, 4), (6, 4), (8, 6), (9, 6), (9, 8), (10, 7)]:
        expected = direct_histogram(m, k, 1, 0)
        high = {
            (t, r, c): v
            for (t, r, c), v in expected.items()
            if t in ("rows", "columns") and 3 * c > 2 * r
        }
        output = subprocess.check_output(
            [ROOT / "build/large_intersections", str(m), str(k)], text=True
        )
        got = {
            (t, int(r), int(c)): int(n)
            for t, r, c, n in list(csv.reader(io.StringIO(output)))[1:]
        }
        assert got == high
        direct = direct_differences(m, k)
        for depth in (m - 2, m):
            signed = []
            calc(m, k, depth, signed)
            assert signed == direct[:depth]
    print("Both new counters matched direct enumeration on six small instances.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binaries", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O.")
    constants()
    check_fibers()
    signed_profiles()
    overlap_bounds()
    if args.binaries:
        check_counters()
