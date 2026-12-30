"""Reproduce the aggregate address census and block histograms."""

import argparse
import csv
import math
import subprocess
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from pathlib import Path

from four_block import future_threshold
from scatter import limits

SHELLS = (20, 24, 28, 32, 36, 38, 40)


def parameters(m):
    a, f = limits(m)
    t = 2 * m - 69 * m // 100
    sigma = 62 * m // 100
    max_u = max(i for i in range(t + 1) if 3 ** (500 * i) <= 2 ** (500 * t + 147 * m))
    shift = max(i for i in range(sigma + m + 1) if 3**i <= 2 ** (sigma + m))
    return (
        " ".join(map(str, (m, future_threshold(m), max_u, shift, *a[1:], *f[1:])))
        + "\n"
    )


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "data"
HEADERS = {
    "shells": "m survive_m N B H clipped k fair_numerator fair_denominator ratio_to_fair G_S G_B G_H",
    "blocks": "m set block start length total squares peak K F max_ratio",
    "bins": "m block residue S B H viable",
    "dispersion": "m block viable blocked Vviable Vblocked cross Fviable Fblocked",
    "refined": "m key n R lo hi Z",
    "partners": "m groups starts agreeing_selections two_sides",
    "screens": "m refinement choices groups starts_before selected_starts selected_addresses forecast passing_fraction",
    "examples": "m refinement key first second third R1 R2 R3 shared_choices",
}


def scan(shells, raw):
    with open(raw, "w") as f:
        subprocess.run(
            [ROOT / "build/address_population"],
            input="".join(map(parameters, shells)),
            text=True,
            stdout=f,
            check=True,
        )


@lru_cache(None)
def facts(m):
    d = 69 * m // 100
    t = 2 * m - d
    sigma = 62 * m // 100
    aa, ff = limits(m)
    _, k, max_u, shift, *_ = map(int, parameters(m).split())
    return d, t, sigma, aa + ff[1:], k, max_u, shift


def row(m, n, key, addr):
    # Independently reconstruct every reported start and check its join.
    d, t, sigma, a, k, max_u, shift = facts(m)
    assert 1 << m <= n < 2 << m
    x = n
    z = lo = hi = 0
    for i in range(4 * m):
        odd = x & 1
        z += odd
        x = (3 * x + 1 if odd else x) // 2
        assert z >= a[i + 1]
        if i + 1 == sigma:
            xs, w = x, z
        if i + 1 == t:
            s, u = x % (1 << d), z
        if i + 1 == 2 * m:
            v = z
        if i >= 2 * m:
            if i % 2:
                hi |= odd << (i // 2 - m)
            else:
                lo |= odd << (i // 2 - m)
    assert z - v >= k and 5 * v < 7 * m and u <= max_u
    assert key == (((s * 64 + w) * 64 + u) * 64 + v)
    assert addr == xs % 3 ** (w + u - shift)
    y = n % (1 << sigma)
    for _ in range(sigma):
        y = (3 * y + 1 if y & 1 else y) // 2
    assert xs == y + 3**w * (n >> sigma)
    return n, addr, lo, hi, x


def margins(x):
    return x[2].bit_count(), x[3].bit_count(), (x[2] & x[3]).bit_count()


@lru_cache(None)
def prediction(sizes, b):
    # Exact integer numerator until division. Condition on the anchor's list.
    t = 4**b
    ans = 0
    for i, c in enumerate(sizes):
        none, one, all_count = 1, 0, 1
        for j, r in enumerate(sizes):
            if i == j:
                continue
            miss = (t - 1) ** r
            all_count *= t**r
            none, one = none * miss, one * miss + none * (t**r - miss)
        ans += c * (1 - (none + one) / all_count)
    return ans


def masks(m, rows):
    return [
        [(1 << m) - 1 ^ ((a[2] ^ b[2]) | (a[3] ^ b[3])) for b in rows] for a in rows
    ]


def screen(m, rows):
    # Every accepted anchor lies in a triple of distinct agreeing addresses.
    b = (m + 19) // 20
    ids = [x[1] for x in rows]
    if len(set(ids)) < 3:
        return 0, 0, None
    agree = masks(m, rows)
    example = None
    if len(rows) == 3:
        val = math.comb((agree[0][1] & agree[0][2]).bit_count(), b)
        return 3 * val, 3 * val, (rows, val) if val else None

    # Bit (m*i+j) represents selection (i,j), bit i for a singleton.
    def subsets(bits):
        if b == 1:
            return bits
        out = 0
        while bits:
            low = bits & -bits
            bits -= low
            out |= bits << (m * (low.bit_length() - 1))
        return out

    keep = [0] * len(rows)
    for i, j, k in combinations(range(len(rows)), 3):
        if len({ids[i], ids[j], ids[k]}) != 3:
            continue
        sel = subsets(agree[i][j] & agree[i][k])
        if sel and example is None:
            example = ([rows[i], rows[j], rows[k]], sel.bit_count())
        keep[i] |= sel
        keep[j] |= sel
        keep[k] |= sel
    collapsed = 0
    for i, v in enumerate(keep):
        for j in range(i):
            if ids[i] == ids[j]:
                v &= ~subsets(agree[i][j])
        collapsed += v.bit_count()
    return sum(v.bit_count() for v in keep), collapsed, example


class Study:
    def __init__(self, m, S):
        self.m = m
        self.S = S
        self.bins = {}
        self.counts = [Counter(), Counter()]
        self.models = Counter()
        self.examples = {}
        self.refined = []

    def group(self, key, pairs):
        m = self.m
        g = [row(m, n, key, addr) for n, addr in zip(pairs[::2], pairs[1::2])]
        assert len({x[0] for x in g}) == len(g) and len({x[1] for x in g}) >= 3
        bytype = defaultdict(list)
        for a in g:
            bytype[margins(a)].append(a)
        for i, groups in enumerate(([g], bytype.values())):
            for r in groups:
                if len(r) < 3:
                    continue
                sizes = tuple(sorted(Counter(x[1] for x in r).values()))
                if len(sizes) < 3:
                    continue
                if i == 1:
                    self.refined.append((key, r))
                c = self.counts[i]
                c["groups"] += 1
                c["starts"] += len(r)
                after, cells, example = screen(m, r)
                c["after"] += after
                c["cells"] += cells
                if i == 0:
                    self.models[sizes] += 1
                if example and i not in self.examples:
                    trio, choices = example
                    self.examples[i] = [
                        key,
                        *[a[0] for a in trio],
                        *[a[1] for a in trio],
                        choices,
                    ]

    def report(self, db):
        m = self.m
        _, N, B, H, _ = self.S
        k = future_threshold(m)
        fair = sum(math.comb(2 * m, i) for i in range(k, 2 * m + 1))
        G = []
        for p, P in enumerate((N, B, H)):
            L = []
            for j in range(8):
                a = 2 * m * j // 8
                l = 2 * m * (j + 1) // 8 - a
                h = self.bins[p, j]
                assert sum(h) == P and len(h) == 1 << l
                squares = sum(x * x for x in h)
                if P:
                    K = (1 << l) * squares / P**2
                    F = ((1 << l) * squares - P**2) / (P * ((1 << l) - 1))
                    peak = (1 << l) * max(h) / P
                    L.append(math.log2(K))
                else:
                    K = F = peak = ""
                db["blocks"].append(
                    [m, "SBH"[p], j, 2 * m + a, l, P, squares, max(h), K, F, peak]
                )
            G.append(sum(L) / (2 * m) if P else "")
        db["shells"].append(
            [
                m,
                *self.S,
                k,
                fair,
                1 << (2 * m),
                B * (1 << (2 * m)) / (N * fair) if N else "",
                *G,
            ]
        )
        for j in range(8):
            base = self.bins[0, j]
            viable = self.bins[3, j]
            blocked = [x - y for x, y in zip(base, viable)]
            assert min(blocked) >= 0
            V, L = sum(viable), sum(blocked)
            q = len(base)
            # Q times the centered sum of squares. Keep the signed cross term.
            v = q * sum(x * x for x in viable) - V * V
            z = q * sum(x * x for x in blocked) - L * L
            c = 2 * (q * sum(x * y for x, y in zip(viable, blocked)) - L * V)
            db["dispersion"].append(
                [
                    m,
                    j,
                    V,
                    L,
                    v,
                    z,
                    c,
                    v / ((q - 1) * V) if V else "",
                    z / ((q - 1) * L) if L else "",
                ]
            )
            for r, counts in enumerate(zip(*(self.bins[p, j] for p in range(4)))):
                db["bins"].append([m, j, r, *counts])
        b = (m + 19) // 20
        possible = Counter()
        for key, g in self.refined:
            for item in g:
                db["refined"].append([m, key, *item])
            # Retain the complete shared list. Even before exact tables and
            # terminal tests, a second distinct suffix has to be present.
            for U in combinations(range(m), b):
                lists = defaultdict(set)
                for x in g:
                    word = tuple(((x[2] >> i) & 1) + 2 * ((x[3] >> i) & 1) for i in U)
                    lists[word].add(x[1])
                for word, ids in lists.items():
                    if len(ids) >= 3:
                        possible[key % (64**3), margins(g[0]), U, word] += 1
        db["partners"].append(
            [
                m,
                len(self.refined),
                sum(len(g) for _, g in self.refined),
                sum(possible.values()),
                sum(z * (z - 1) // 2 for z in possible.values()),
            ]
        )
        C = math.comb(m, b)
        model = C * sum(
            count * prediction(sizes, b) for sizes, count in sorted(self.models.items())
        )
        for i, c in enumerate(self.counts):
            level = ("coarse", "refined")[i]
            db["screens"].append(
                [
                    m,
                    level,
                    C,
                    c["groups"],
                    c["starts"],
                    c["after"],
                    c["cells"],
                    "" if i else model,
                    c["after"] / (C * H) if H else "",
                ]
            )
            if i in self.examples:
                db["examples"].append([m, level, *self.examples[i]])


def tabulate(raw):
    db = {k: [] for k in HEADERS}
    study = None
    with open(raw) as f:
        for line in f:
            flag = line[0]
            m, *data = map(int, line[2:].split())
            if flag == "S":
                assert study is None
                study = Study(m, data)
            else:
                assert study.m == m
                if flag == "K":
                    study.bins[data[0], data[1]] = data[2:]
                elif flag == "G":
                    study.group(data[0], data[1:])
                else:
                    assert flag == "E"
                    study.report(db)
                    study = None
    assert study is None
    return db


def save(db):
    assert tuple(q[0] for q in db["shells"]) == SHELLS
    for k, v in db.items():
        with open(OUTPUT / f"address_population_{k}.csv", "w", newline="") as file:
            out = csv.writer(file, lineterminator="\n")
            out.writerow(HEADERS[k].split())
            out.writerows(v)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--raw", type=Path)
    args = parser.parse_args()
    raw = args.raw or ROOT / "build/address_population.raw"
    if args.raw is None:
        scan(SHELLS, raw)
    save(tabulate(raw))
