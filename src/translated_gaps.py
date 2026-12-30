"""Registered translated-gap tests and exact Hall deficits, commit 710c902."""

import argparse
import csv
import gzip
import subprocess
from bisect import bisect_left, bisect_right
from fractions import Fraction
from functools import cache
from itertools import groupby
from pathlib import Path

import sparse_siblings as prev
from sparse_gap_tests import shift

ROOT = prev.ROOT
SHELLS = prev.SHELLS
HEADER = "m,b,r,g,count,same,scaled,support\n"
SHELL = ["m", "N", "B", "sumY", "sumZ", "good", "good_high"]
IDS = ["m", "b", "r", "first", "best"]
FIELDS = [
    "pairs",
    "rows",
    "mass",
    "diag",
    "off",
    "signed",
    "first_overlap",
    "best_overlap",
    "allowed",
    "free",
    "retained",
    "surplus",
    "deficit",
    "kept_count",
    "positive",
    "negative",
    "tail",
    "central",
    "full_defect",
    "full_allowed",
    "first_support",
    "best_support",
    "sametotal",
    "bins",
]


def path(key):
    if key == "raw":
        return ROOT / "data/translated_gaps_raw.csv.gz"
    return ROOT / f"data/translated_gaps_{key}.csv"


def save(k, rows):
    with path(k).open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load(k):
    with path(k).open() as f:
        return [{k: int(v) for k, v in x.items()} for x in csv.DictReader(f)]


def run(ms, dest):
    with dest.open("w") as f:
        subprocess.run(
            [ROOT / "build/translated_gaps"],
            text=True,
            input="".join(prev.parameters(m) for m in ms),
            stdout=f,
            check=True,
        )


def store_raw(file):
    shells = []
    with (
        file.open("rb") as fh,
        path("raw").open("wb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as out,
    ):
        out.write(HEADER.encode())
        selected = False
        for s in fh:
            if s.startswith(b"shell,"):
                z = dict(zip(SHELL, map(int, s.rstrip().split(b",")[1:]), strict=True))
                selected = z["m"] in SHELLS
                if selected:
                    shells.append(z)
            elif selected:
                out.write(s)
    assert tuple(x["m"] for x in shells) == SHELLS
    save("shells", shells)


def raw_data():
    with gzip.open(path("raw"), "rt") as f:
        assert next(f) == HEADER
        yield from (tuple(map(int, s)) for s in csv.reader(f))


def transport(a, b, radius):
    # Each entry gives a folded phase coordinate followed by its integer mass.
    a, b = [list(x) for x in a], [list(x) for x in b]
    i = j = flow = 0
    while i < len(a) and j < len(b):
        if a[i][0] + radius < b[j][0]:
            i += 1
        elif b[j][0] + radius < a[i][0]:
            j += 1
        else:
            v = min(a[i][1], b[j][1])
            a[i][1] -= v
            b[j][1] -= v
            flow += 2 * v
            i += not a[i][1]
            j += not b[j][1]
    return flow


def cuts(plus, minus, a):
    # Unmatched negative mass by Hall. The radial domain is [0,2a).
    xs = []
    cumulative = [0]
    for x, v in plus:
        xs.append(x)
        cumulative.append(cumulative[-1] + v)
    neg = sum(v for x, v in minus)
    base = max(0, neg - cumulative[-1])
    head = tail = seen = 0
    for x, v in minus:
        if x > a:
            tail = max(
                tail, neg - seen - cumulative[-1] + cumulative[bisect_left(xs, x - a)]
            )
        seen += v
        if x < a:
            head = max(head, seen - cumulative[bisect_right(xs, x + a)])
    return head, tail, base


def analyze(key, rows):
    m, b, r = key
    t = 3 * m // 4
    L = 1 << (m - t)
    q = 1 << (b + 1 - t)
    p = pow(3, r, q)
    a = q >> 4
    k = shift(p, q)
    best = min(range(1, (1 << (m // 8)) + 1), key=lambda j: abs(p * j % q - q // 2))
    if abs(p * best % q - q // 2) > a:
        best = k
    assert abs(p * k % q - q // 2) <= a
    # Integer cutoffs include all possible equality cases.
    min_sup = threshold(534, m)
    min_len = threshold(71, m)
    f = {}
    plus = []
    minus = []
    pairs = mass = retained = pos = neg = cnt = total_same = 0
    diag = nv = 0
    for mm, bb, rr, g, n, same, weight, sup in rows:
        assert (mm, bb, rr) == key and 0 < sup <= n and 0 <= g < L
        y = p * g % q
        x = min(y, q - y, abs(q // 2 - y))
        sign = abs(q // 2 - y) > q // 4
        assert x < 2 * a and same == sign * n
        pairs += n
        mass += weight
        total_same += same
        if g == 0:
            assert diag == 0
            diag = weight
            nv = n
            continue
        assert n % 2 == weight % 2 == 0 and g not in f
        assert 2 * sup <= n and weight <= 2 * sup * L * 8
        assert (abs((y + k * p) % q - q // 2) > q // 4) != sign
        f[g] = f[-g] = weight // 2
        (plus if sign else minus).append((x, weight))
        if g > min_len and sup > min_sup:
            cnt += 1
            retained += weight
            if sign:
                pos += weight
            else:
                neg += weight
    assert diag > 0 and mass <= L * nv
    plus.sort()
    minus.sort()

    def overlap(j):
        pair = cover = 0
        for g, v in f.items():
            partner = f.get(g - j, 0)
            pair += min(v, partner)
            if partner:
                cover += v
        return pair, cover

    A, sa = overlap(k)
    B, sb = overlap(best)
    off = mass - diag
    signed = off - 2 * sum(v for _, v in minus)
    free = off - abs(signed)
    C = transport(plus, minus, a)
    head, tail, base = cuts(plus, minus, a)
    assert C == off - signed - 2 * max(head, tail, base)
    assert max(A, B) <= C <= free and signed + diag >= 0
    with_self = [(0, diag)] + plus
    full_head, full_tail, full_base = cuts(with_self, minus, a)
    full = transport(with_self, minus, a)
    assert full_head == full_base == 0 and full_tail == tail
    assert full == off - signed - 2 * tail
    vals = [
        m,
        b,
        r,
        k,
        best,
        pairs,
        nv,
        mass,
        diag,
        off,
        signed,
        A,
        B,
        C,
        free,
        retained,
        max(0, pos - neg),
        max(0, neg - pos),
        cnt,
        pos,
        neg,
        tail,
        head,
        mass - full,
        full,
        sa,
        sb,
        total_same,
        len(f) // 2,
    ]
    return dict(zip(IDS + FIELDS, vals, strict=True))


@cache
def threshold(x, m):
    # floor(2^(xm/1000)), memoized below
    lo, hi = 0, 1 << ((x * m) // 1000 + 1)
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid**1000 <= 1 << (x * m):
            lo = mid
        else:
            hi = mid
    return lo


def block(m, b):
    return max(j for j in range(8) if 2 * m + j * m // 4 <= b)


def aggregate(rows, by_block):
    def label(r):
        m = r["m"]
        return (m, block(m, r["b"])) if by_block else (m,)

    result = []
    for key, group in groupby(rows, key=label):
        data = list(group)
        item = dict(zip(["m", "block"], key))
        item["classes"] = len(data)
        for field in FIELDS:
            item[field] = sum(r[field] for r in data)
        result.append(item)
    return result


def tables():
    triples = [
        analyze(key, data) for key, data in groupby(raw_data(), key=lambda x: x[:3])
    ]
    return {
        "classes": triples,
        "blocks": aggregate(triples, True),
        "summary": aggregate(triples, False),
    }


def registered(rows):
    def div(p, q):
        return Fraction(p, q) if q else None

    results = []
    print("m A B C D E T best-first C-A D-C")
    for d in rows:
        m = d["m"]
        A, B, C, D, T = (
            div(d[k], d["off"])
            for k in ("first_overlap", "best_overlap", "allowed", "free", "retained")
        )
        E = div(d["diag"], d["mass"])
        if None in (A, B, C, D, E, T):
            print(m, "inconclusive")
            return None
        print(m, *(f"{float(x):.8f}" for x in [A, B, C, D, E, T, B - A, C - A, D - C]))
        if m >= 32:
            results.append((A, B, C, D, E, T))
    assert len(results) == 3
    tail = results[1:]
    return [
        all(2 * A > 1 for A, *_ in results) and all(10 * A < 9 for A, *_ in tail),
        all(B > A for A, B, *_ in tail)
        and any(100 * (B - A) >= 3 for A, B, *_ in tail),
        all(100 * C > 85 and 10 * (C - A) >= 1 for A, B, C, *_ in tail),
        all(20 * (D - C) < 1 for A, B, C, D, *_ in tail),
        results[0][4] > results[1][4] > results[2][4]
        and all(2 * v[-1] < 1 for v in tail),
    ]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--from-file", type=Path)
    mode.add_argument("--reuse", action="store_true")
    opt = parser.parse_args()
    if not opt.reuse:
        file = opt.from_file or ROOT / "build/translated-raw.csv"
        if not opt.from_file:
            run(SHELLS, file)
        store_raw(file)
    out = tables()
    for key, rows in out.items():
        save(key, rows)
    print("Predictions", registered(out["summary"]))
