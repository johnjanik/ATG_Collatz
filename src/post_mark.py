"""Preregistered exact Collatz counts and first-passage measurements.

Usage: python3 src/post_mark.py {short,long} [data-directory]
All threshold decisions and binomial sums are integer. The CSV decimals
are rounded only for display. The random stream uses Python 3.12.
"""

import csv
import itertools
import random
import subprocess
import sys
from collections import Counter
from decimal import Decimal, localcontext
from functools import lru_cache
from math import comb
from pathlib import Path

SMALL = (16, 18, 20, 22, 24, 26)
LARGE = (64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048, 3072)


def ratio(x, y):
    with localcontext() as ctx:
        ctx.prec = 20
        return str(Decimal(x) / Decimal(y))


def ceil_power3(j):
    """Least w with 3**w >= 2**j."""
    lo, hi = 0, j
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if 3**mid < 1 << j:
            lo = mid
        else:
            hi = mid
    return hi


def high_cut(m):
    return (ceil_power3(20 * m) - 7 * m + 4) // 5


def half_cut(m):
    return (ceil_power3(20 * m) - 7 * m + 9) // 10


@lru_cache(None)
def table(k):
    """Forward table indexed by residue and inverse table by parity code."""
    fwd, inv = [], [None] * (1 << k)
    for r in range(1 << k):
        x, w, bits = r, 0, 0
        for j in range(k):
            b = x & 1
            x = (3 * x + 1) // 2 if b else x // 2
            bits |= b << j
            w += b
        fwd.append((3**w, x, w, bits))
        inv[bits] = (3**w, (x << k) - 3**w * r, w)
    assert all(item is not None for item in inv)
    return fwd, inv


@lru_cache(None)
def past_table(m):
    """Required cumulative input weight for a fixed eight-bit chunk."""
    need = [ceil_power3(j) for j in range(2 * m + 1)]
    rows = []
    for j in range(0, 2 * m, 8):
        req = []
        for bits in range(256):
            req.append(
                max(
                    need[j + i] - (bits & ((1 << i) - 1)).bit_count()
                    for i in range(1, 9)
                )
            )
        rows.append(req)
    return rows


def prescribed(m, batch):
    """Yield proposals as either None or (n,Y,W_2m)."""
    assert m % 8 == 0
    w = ceil_power3(2 * m) - m // 2
    seed = 861972000 + 10 * m + batch
    rng = random.Random(seed)
    mask = (1 << m) - 1
    inv3 = -pow(3**w, -1, 1 << m)
    fwd, inv = table(8)
    req = past_table(m)
    power = 3**w
    while True:
        codes = bytearray(b"\xff" * (m // 8))
        for j in rng.sample(range(m), m - w):
            codes[j // 8] ^= 1 << (j % 8)
        u, c = 0, 0
        for h, bits in enumerate(codes):
            if u < req[h][bits]:
                break
            fac, link, v = inv[bits]
            c = fac * c + (link << (8 * h))
            u += v
        else:
            assert u == w
            n = (1 << m) + (c * inv3 & mask)
            val = n * power + c
            assert val & mask == 0
            x = val >> m
            for h in range(m // 8, m // 4):
                fac, add, v, bits = fwd[x & 255]
                if u < req[h][bits]:
                    break
                x = (x >> 8) * fac + add
                u += v
            else:
                if 5 * u < 7 * m:
                    yield n, x, u
                    continue
        yield None


def complete(m):
    """Enumerate the eligible shell by lifting one input bit at a time."""
    need = [ceil_power3(j) for j in range(2 * m + 1)]
    powers = [3**i for i in range(m + 1)]

    def visit(i, low, y, w):
        if i == m:
            x = y + powers[w]
            for j in range(m + 1, 2 * m + 1):
                if x & 1:
                    x = (3 * x + 1) // 2
                    w += 1
                else:
                    x >>= 1
                if w < need[j]:
                    return
            if 5 * w < 7 * m:
                yield low + (1 << m), x, w
            return
        for d in (0, 1):
            x = y + d * powers[w]
            u = w + (x & 1)
            if u >= need[i + 1]:
                yield from visit(
                    i + 1, low + (d << i), (3 * x + 1) // 2 if x & 1 else x // 2, u
                )

    return visit(0, 0, 0, 0)


def continuation(x, m):
    halves = []
    for _ in range(2):
        word = 0
        for j in range(0, m, 8):
            b = min(8, m - j)
            fac, add, _, bits = table(b)[0][x & ((1 << b) - 1)]
            word |= bits << j
            x = (x >> b) * fac + add
        halves.append(word)
    return halves[0], halves[1], x


def fair_count(m):
    """Count fair words that visit 100*(20*a-11*i) >= 27*m."""
    live = [1]
    for i in range(1, 2 * m + 1):
        cap = (27 * m + 1100 * i - 1) // 2000
        old = live
        live = [1] + [a + b for a, b in itertools.pairwise(old)]
        if cap >= len(old):
            live.append(old[-1])
    return (1 << (2 * m)) - sum(live)


@lru_cache(None)
def tail(n, k):
    """20^n times the upper tail at k with p=11/20."""
    k = max(0, k)
    if k > n:
        return 0
    term = comb(n, k) * 11**k * 9 ** (n - k)
    value = term
    for j in range(k, n):
        term = term * (n - j) * 11 // (9 * (j + 1))
        value += term
    return value


class Audit:
    def __init__(self, m, small):
        self.m = m
        self.small = small
        self.k = high_cut(m)
        self.N = self.B = self.first = self.second = self.draws = 0
        self.sumn = self.sumY = self.sumZ = 0
        self.states = Counter()
        self.entries = Counter()
        self.band = Counter()
        self.high_at_entry = 0
        self.rows = []

    def vote(self, row):
        self.draws += 1
        if row is None:
            return
        n, y, u = row
        m, k = self.m, self.k
        U, V, z = continuation(y, m)
        x, ycount = U.bit_count(), V.bit_count()
        self.first += x
        self.second += ycount
        self.sumn += n
        self.sumY += y
        self.sumZ += z
        self.states[u] += 1
        self.N += 1
        high = x + ycount >= k
        self.B += high
        if self.small:
            self.rows.append((U, V))
        # In the complete shells we separately certify the automatic rule.
        # For the slice we test a predictable surrogate, never a graph mark.
        a = 0
        entered = False
        word = U | (V << m)
        target = 20 * k - 22 * m - 9
        for h in range(0, 2 * m, 8):
            chunk = (word >> h) & 255
            if not self.small:
                v = 20 * a - 11 * h
                if (entered or 100 * (v + 72) < 27 * m) and (
                    5 * (v + 72 - target) < -m or 5 * (v - 88 - target) > m
                ):
                    a += chunk.bit_count()
                    continue
            for i in range(h, min(h + 8, 2 * m)):
                d = 20 * a - 11 * i
                if not entered and (i >= 1 if self.small else 100 * d >= 27 * m):
                    self.entries[i, a] += 1
                    self.high_at_entry += high
                    entered = True
                bit = chunk & 1
                if entered and 5 * abs(target - d) <= m:
                    self.band[i, a] += 20 * bit - 11
                a += bit
                chunk >>= 1
        assert a == x + ycount
        if not entered and 100 * (20 * a - 22 * m) >= 27 * m:
            self.entries[2 * m, a] += 1
            self.high_at_entry += high
            entered = True
        assert entered or not high

    def summary(self, batch, fair):
        m, k, N = self.m, self.k, self.N
        if self.small:
            # All active at i=0. The state then records W_2m alone.
            assert max(self.states.values()) ** 2000 * (1 << (11 * m)) < N**2000
            assert sum(self.entries.values()) == N
        base = 20 ** (2 * m)
        credit = sum(
            count * 20**i * tail(2 * m - i, k - a)
            for (i, a), count in self.entries.items()
        )
        debit = self.high_at_entry * base
        band = 0
        for (i, a), weight in self.band.items():
            r = 2 * m - i - 1
            j = k - a - 1
            if weight and 0 <= j <= r:
                band += weight * 20**i * comb(r, j) * 11**j * 9 ** (r - j)
        assert self.B == self.high_at_entry
        return {
            "m": m,
            "batch": batch,
            "draws": self.draws,
            "N": N,
            "B": self.B,
            "k": k,
            "first_weight_sum": self.first,
            "second_weight_sum": self.second,
            "largest_initial_state": max(self.states.values()),
            "crossings": sum(self.entries.values()),
            "fair_crossing": ratio(fair, 1 << (2 * m)) if fair is not None else "",
            "entry_credit": ratio(credit, N * base),
            "full": ratio(debit - credit, N * base),
            "band": ratio(band, N * base),
            "sum_n": self.sumn,
            "sum_Y": self.sumY,
            "sum_Z": self.sumZ,
        }


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(mode, directory):
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    small = mode == "short"
    assert mode in ("short", "long")
    directory.mkdir(exist_ok=True, parents=True)
    output = []
    events = []
    pairs = []
    for m in SMALL if small else LARGE:
        fair = None if small else fair_count(m)
        for batch in (-1,) if small else (0, 1):
            audit = Audit(m, small)
            for row in complete(m) if small else prescribed(m, batch):
                audit.vote(row)
                if not small and audit.N == (8192 if m <= 1024 else 4096):
                    break
            rec = audit.summary(batch, fair)
            output.append(rec)
            print(
                *(
                    rec[x]
                    for x in (
                        "m",
                        "batch",
                        "draws",
                        "N",
                        "B",
                        "crossings",
                        "fair_crossing",
                        "full",
                        "band",
                    )
                ),
                flush=True,
            )
            events.extend(
                {
                    "m": m,
                    "batch": batch,
                    "i": i,
                    "a": a,
                    "entries": audit.entries[i, a],
                    "band_signed_units": audit.band[i, a],
                }
                for i, a in sorted(audit.entries.keys() | audit.band.keys())
            )
            if small:
                raw = "".join(f"{x} {y}\n" for x, y in audit.rows)
                result = subprocess.run(
                    ["build/post-mark/distance", str(m), str(half_cut(m))],
                    input=raw,
                    text=True,
                    check=True,
                    capture_output=True,
                )
                for line in result.stdout.splitlines():
                    side, d, count = line.split()
                    pairs.append(
                        {
                            "m": m,
                            "side": side,
                            "distance": int(d),
                            "ordered_pairs": int(count),
                        }
                    )
            write_csv(directory / f"post_mark_{mode}.csv", output)
            write_csv(directory / f"post_mark_{mode}_events.csv", events)
        tail.cache_clear()
    if small:
        write_csv(directory / "post_mark_distances.csv", pairs)


if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2]) if len(sys.argv) > 2 else Path("data"))
