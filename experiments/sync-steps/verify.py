"""Independent integrity, small finite-law and exact arithmetic checks."""

from reference import *
from first import dp
from thresholds import low
from itertools import product
from math import isclose, isqrt


def direct(tags):
    for s in tags:
        labels = set()
        terminals = set()
        seen = set()
        coll = 0
        total = 0
        with open("build/" + s + ".txt") as fp:
            for i, line in enumerate(fp):
                row = list(map(int, line.split()))
                x = (row[1] << 64) + row[2]
                assert 1 << 126 <= x < 1 << 127
                if x % (6**48) in seen:
                    coll += 1
                seen.add(x % (6**48))
                assert x not in labels
                labels.add(x)
                if row[4] < 142 and i % 500:
                    continue
                total += 1
                assert x % 1296 == row[12]
                w = 0
                for j in range(14):
                    word = 0
                    entry = x
                    v = 0
                    offset = 0
                    for k in range(36):
                        b = x & 1
                        word += b << k
                        w += b
                        v += b
                        if b:
                            offset = 3 * offset + (1 << k)
                        x = (3 * x + 1) // 2 if b else x // 2
                        assert w >= low[36 * j + k + 1]
                    assert x % 1296 == row[13 + j]
                    assert (x << 36) == 3**v * entry + offset
                    if j < 6:
                        assert w == row[27 + j]
                    if j == 6:
                        assert w == row[3] and w <= 176
                    if j >= 7:
                        assert word == row[5 + j - 7]
                assert w == row[3] + row[4]
                assert x not in terminals
                terminals.add(x)
        print(
            "direct verified",
            s,
            len(labels),
            total,
            "collisions at cut zero mod 6^48",
            coll,
            flush=True,
        )
        assert not coll


def small():
    # Exhaustively permute every pair of four-letter rows, grouped by weights.
    out = defaultdict(Counter)
    for x, y in product(range(256), repeat=2):
        f = sum(bool((x ^ y) >> (2 * i) & 3) for i in range(4))
        out[x.bit_count(), y.bit_count()][f] += 1
    for (u, v), hist in out.items():
        p = bit_miss(u, v, 4) @ letter_miss(4)
        assert np.allclose([hist[i] / sum(hist.values()) for i in range(5)], p)
    # Verify DP denominators directly with 36-bit subsets at extreme weights.
    T = dp()
    for a, b in [(0, 0), (1, 1), (2, 2), (0, 2)]:
        from itertools import combinations

        rows = defaultdict(list)
        m = 3**b
        for w in range(max(1, b), 3):
            for odd in combinations(range(36), w):
                word = sum(1 << t for t in odd)
                r = 0
                for t in range(36):
                    r = (((3 * r + 1) if (word >> t) & 1 else r) * 5) % m
                rows[w, word % (2**a), r].append(word)
        for (w, p, r), lst in rows.items():
            for u in range(w, 3):
                rhs = rows.get((u, p, r), [])
                if not rhs:
                    continue
                hist = Counter(
                    (((x ^ y) | ((x ^ y) >> 1)) & 0x555555555).bit_count()
                    for x in lst
                    for y in rhs
                )
                assert np.allclose(
                    [hist[d] / sum(hist.values()) for d in range(19)],
                    T[a, b, p, w, u, r],
                )
    print("Exhaustive tests passed")


def finals():
    t = list(read(OUT / "nested.csv"))
    for group in ["G", "H"]:
        n = (
            next(
                r
                for r in t
                if r["sample"] == "ABC"
                and r["population"] == group
                and r["rule"] == "M1k6"
            )
            if group == "G"
            else None
        )
        if n:
            assert int(n["pairs"]) == 2884
    for k in ["D", "E", "within", "old", "fresh"]:
        records = [r for r in read(OUT / "path_recurrence.csv") if r["sample"] == k]
        for r in records:
            if r["window"] == "mean":
                continue
            assert (
                abs(float(r["hit"]) - float(r["boundary_hit"]) - float(r["hit_gap"]))
                < 1e-9
            )
    z = list(read(OUT / "population.csv"))
    for g, ref in [("G", 14.000029379576748), ("H", 13.585322123693615)]:
        r = next(
            v
            for v in z
            if v["sample"] == ("old" if g == "H" else "within") and v["population"] == g
        )
        assert abs(float(r["total_per_test"]) * 7 - ref) < 1e-10
    print("Earlier endpoint checks passed")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        small()
        finals()
    else:
        direct(sys.argv[1])
