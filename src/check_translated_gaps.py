"""Independent tests for every-time gap measurements and theoretical margins."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory

import translated_early as early
import translated_gaps as tg
import translated_rank as rank
import translated_residues as residues
from check_exceptional import brute
from check_sparse_siblings import constants as earlier


def margins():
    earlier()
    nu = F(".79193428")
    beta = nu - F(".75") * F(".94995554") - F(".0075")
    assert beta > F(".07196")
    assert beta - F(".03") - F(".04") > F(".00196")
    assert F(".75") - F(".74") - F(".0075") > 0
    assert F(".534") + F(".0075") + F(".25") - nu < -F(".00043")
    assert F(".071") - beta < -F(".00096")
    assert F(".22") - F(".04") == F(".18")
    assert F(".25") - F(".18") == F(".07")
    assert 6**1000 < 2**2585
    assert F(".25") - F(".004") - F(".04") - F(".18") - F(".02585") == F(".00015")
    assert F(".9986") ** 2 > F(".9972")
    assert F(".0056") - F(".0028") - F(".001") == F(".0018")
    assert F(".08") ** 2 - F(9, 8) * F(".0056") == F(1, 10000)
    assert 2 * F(".0034") ** 2 / F(".69315") / 128 > F(".00000026")
    assert 2 * F("0.63092975") - F(".7") - F(".54") - F(".46") * F(".04") > F(".0034")
    from check_shared import PL

    assert PL > F("0.63092975")
    for m in tg.SHELLS:
        for a in (*rank.SUPPORT, 71):
            x = tg.threshold(a, m)
            assert x**1000 <= 1 << (a * m) < (x + 1) ** 1000


def explicit(m):
    t = 3 * m // 4
    L = 1 << (m - t)
    starts = list(brute(m))
    sizes = Counter(n % (1 << t) for (n, _, _), _, _ in starts)
    k = next(w for w in range(2 * m + 1) if 3 ** (5 * w + 7 * m) >= 1 << (20 * m))
    blocks = [2 * m + j * m // 4 for j in range(8)]
    cells = defaultdict(list)
    good = hits = 0
    for (n, y, z), bits, hit in starts:
        w = n % (1 << t)
        if sizes[w] == L:
            continue
        x = n
        c = r = 0
        ok = True
        votes = []
        for i in range(4 * m):
            bit = x % 2
            if i in blocks:
                e = i - 2 * m
                eligible = sum(bits[:e]) + 2 * m - e >= k
            if i >= 2 * m and eligible:
                assert x << i == 3**r * n + c and bits[i - 2 * m] == bit
                # Use the exact additive numerator of the whole path.
                q = 8 * (3**r * w + c) // (1 << (i + 1)) % 8
                votes.append(((i, r, w, q), (n // (1 << t), bit)))
            if bit:
                c = 3 * c + (1 << i)
            r += bit
            x = (3 * x + 1) // 2 if bit else x // 2
            if i + 1 == 2 * m:
                assert y == x
            if i + 1 > 2 * m:
                ok &= 3 ** (100 * r) >= 1 << (100 * (i + 1) - 74 * m)
        assert x == z
        if not ok or 3 ** (100 * r) < 1 << (351 * m):
            continue
        good += 1
        hits += hit
        for key, pair in votes:
            cells[key].append(pair)
    shell = [
        m,
        len(starts),
        sum(a[2] for a in starts),
        *(sum(row[0][i] for row in starts) % (1 << 64) for i in (1, 2)),
        good,
        hits,
    ]
    all_pairs = defaultdict(Counter)
    words = defaultdict(set)
    for (b, r, w, q), cell in cells.items():
        unit = L >> (len(cell) - 1).bit_length()
        for v, x in cell:
            for u, y in cell:
                key = (m, b, r, abs(v - u))
                words[key].add(w)
                all_pairs[key][0] += 1
                all_pairs[key][1] += x == y
                all_pairs[key][2] += unit
    return shell, [
        (*key, *(all_pairs[key][i] for i in range(3)), len(words[key]))
        for key in sorted(all_pairs)
    ]


def direct_cut(key, rows):
    # Enumerate all cuts of the original, unfolded, weighted bipartite graph.
    m, b, r = key
    q = 1 << (b + 1 - 3 * m // 4)
    p = pow(3, r, q)
    mass = {}
    pos = []
    neg = []
    for _, _, _, g, n, s, v, _ in rows:
        if not g:
            continue
        for h in (g, -g):
            mass[h] = v // 2
            (pos if s == n else neg).append(h)
    if len(pos) > len(neg):
        pos, neg = neg, pos
    if len(pos) > 11:
        return False
    best = sum(mass.values())
    adj = {i: {j for j in neg if abs((i - j) * p % q - q // 2) <= q // 16} for i in pos}
    for mask in range(1 << len(pos)):
        side = {v for i, v in enumerate(pos) if mask >> i & 1}
        cost = sum(mass[i] for i in pos if i not in side)
        cost += sum(mass[j] for j in set().union(*(adj[i] for i in side)))
        best = min(best, cost)
    data = tg.analyze(key, rows)
    assert data["allowed"] == 2 * best
    return True


def small():
    with TemporaryDirectory() as d:
        path = Path(d) / "small.csv"
        tg.run([16, 19], path)
        shells = {}
        raw = defaultdict(list)
        with path.open() as f:
            for row in csv.reader(f):
                if row[0] == "shell":
                    shells[int(row[1])] = list(map(int, row[1:]))
                else:
                    raw[int(row[0])].append(tuple(map(int, row)))
        for m in (16, 19):
            shell, rows = explicit(m)
            assert shell == shells[m] and rows == raw[m]
            tested = 0
            for key, part in groupby(rows, lambda z: z[:3]):
                data = list(part)
                rank.rank(key, data)
                tested += direct_cut(key, data)
            print(
                f"m={m}: {len(rows)} exact gap records, {tested} unfolded minimum cuts"
            )


def verify():
    shells = tg.load("shells")
    assert tuple(x["m"] for x in shells) == tg.SHELLS
    for name in ["shells", "floor"]:
        data = tg.prev.load(name)
        for x, y in zip(shells, data, strict=True):
            assert all(x[k] == v for k, v in y.items() if k != "t")
    old = tg.prev.load("quarters")
    expected = {
        (r["m"], r["block"]): r["votes"] for r in old if r["quarter"] == r["d"] == 0
    }
    # The first J=4 probe is also a J=32 entrance when its length is one.
    outer = {
        (r["m"], r["weight"], r["g"]): (r["count"], r["same"], r["scaled"])
        for r in tg.prev.load("gaps")
        if not r["end"] and r["m"] // 16 == 1
    }
    records = {}
    for m, b, r, g, n, s, v, u in tg.raw_data():
        if b == 2 * m and m // 16 == 1:
            records[m, r, g] = n, s, v
    assert records == outer
    tables = tg.tables()
    for name, rows in tables.items():
        assert tg.load(name) == rows
    counted = Counter()
    for x in tables["classes"]:
        m, b, r = x["m"], x["b"], x["r"]
        counted[m, b] += x["rows"]
        q = 1 << (b + 1 - 3 * m // 4)
        p = pow(3, r, q)
        k = x["first"]
        assert all(abs(j * p % q - q // 2) > q // 16 for j in range(1, k))
        err = abs(k * p % q - q // 2)
        # Full weight lower bound on TV also applies to off-diagonal overlap:
        # restoring the diagonal can only increase overlap.
        assert (x["mass"] - x["first_overlap"]) * q >= 2 * err * x["mass"]
    assert counted == {
        (m, b): expected[m, tg.block(m, b)]
        for m in tg.SHELLS
        for b in range(2 * m, 4 * m)
    }
    print(
        f"All {len(counted)} time slices and {len(records)} earlier gap records agree."
    )
    assert tg.registered(tables["summary"]) == [True] * 5
    out = rank.diagnostics()
    for name, rows in out.items():
        assert tg.load(name) == rows
    for row in out["support"]:
        if row["per_mille"] == 534:
            s = next(z for z in tables["summary"] if z["m"] == row["m"])
            assert (row["weight"], row["positive"], row["negative"]) == (
                s["retained"],
                s["surplus"],
                s["deficit"],
            )
    print("All registered and exploratory tables verified.")


if __name__ == "__main__":
    margins()
    small()
    verify()
    res = residues.compute()
    assert res == tg.load("residues")
    for row, total in zip(res, tg.load("summary"), strict=True):
        assert row["off"] == total["off"]
        assert max(row["mod_flow"], row["val_flow"]) <= total["allowed"]
        assert 0 <= row["absolute_num"] <= row["off"] * row["absolute_den"]
        assert (
            abs(row["projected_num"]) * row["absolute_den"]
            <= row["absolute_num"] * row["projected_den"]
        )
    assert early.tables() == tg.load("early")
    print("First four positions and extended shell checksums verified.")
