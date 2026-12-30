"""Literal orbits, rational constants, and cross-study checks for sparse signs."""

import itertools
from collections import Counter, defaultdict
from fractions import Fraction as F

import sparse_gap_tests as gaps
import sparse_siblings as ss
from check_exceptional import brute
from check_parity_splits import constants as previous
from check_shared import PL, PU, entropy, logs


def constants():
    previous()
    alpha = logs(3)[0]
    sig = F(".79193428")
    hp = F(".94995554")
    assert entropy(PL, 0) < hp
    assert entropy(2 * PU - F(".5"), 1) > sig
    assert 1 - F("1.4") * alpha < 0
    assert 2 * alpha * (2 * PL - F(".7")) - 2 > F("-.219")
    # Rises and loss budgets in the progressing lifts.
    assert F(".25") * (1 - entropy(F(".54"), 0)) > 13 * F(".00004")
    assert F(".75") - F("3.25") * (1 - alpha * F(".46")) < 0  # use survival at 2m
    assert F(".75") - F("1.25") * (1 - alpha * F(".46")) > F(".4")
    assert F(".75") - 2 * (1 - alpha * F(".46")) > F(".20")
    assert F(".0046") / 8 - 13 * F(".00004") - F(".00003") > F(".00001")
    assert F(".25") * (1 - entropy(F(".515"), 0)) > 5 * F(".000032")
    assert 2 * PL - F(".515") * F("1.25") > F(".618")
    assert F(".25") + F(".75") * entropy(F(".618") / F(".75"), 0) < F(".75344")
    # An explicitly sparse surviving class.
    u = F(".6354")
    assert F(".25") * (1 - entropy(F(".501"), 0)) > 5 * F(".00000014")
    assert u + F(".501") * F("1.25") < 2 * PL
    assert alpha * u - F(".75") > F(".24")
    assert F(".24") * (1 - entropy(F(".50625"), 1)) < F(".0000271")
    b = u + F(".24") * F(".50625")
    assert b + F(".505") - F(".00002") > 2 * PU
    assert b + F(".505") + F(".00002") < F("1.4")
    assert alpha * b - (1 - alpha / 2) * F("1.01") > F(".98")
    assert F(".25") + F(".75") * entropy(u / F(".75"), 1) - F(".000028") > F(".71257")
    # Cap on the number of cells and effect of the deep floor.
    assert sig - F(".75") * hp > F(".0794676")
    assert sig - F(".63") * hp - F(".12") + F(".0046") / 8 > F(".074037")
    assert sig - F(".51") * hp - F(".24") + F(".000003") > F(".067459")
    assert sig - F(".75") * hp - F(".06") + F(".0046") / 16 > F(".019755")
    assert sig - F(".78316") > F(".00877")
    assert F(".75") - F(".49") + F(".019") == F(".279")
    assert F(".25") - F(".019") == F(".231")
    assert F(".0000014") / 16 > F(".000000087")
    assert F(".0794") + F(".75") * hp < sig - F(".000067")
    assert (F(".00003") * 38) * F(".69315") * 1024 < 1
    for pieces, beta, support in [
        (4, F(".01946"), F(".481")),
        (32, F(".07196"), F(".534")),
    ]:
        assert sig - F(".75") * hp - F(".24") / pieces > beta
        assert sig - support - F(".24") / pieces - F(".25") > F(".0004")
        assert 2 * F(".022") ** 2 / F(".69315") / 4 / pieces > F(".0000108")
    assert (2 * PL - F(".7")) - F(".52001") - F(".48") * F(".04") > F(".022")
    assert F(".75") - F(".74") - F(".24") / 32 > F(".002")
    assert 2 * F(".0007") ** 2 / F(".69315") > F(".0000014")
    assert 8 * F(".020") ** 2 / F(".69315") > F(".004616")
    assert 39 + 152 * (logs(3)[1] - 1) < 128
    print("Rational bounds verified.")


def score(hist):
    v = list(hist.values())
    return {
        "votes": sum(e + o for e, o in v),
        "cells": len(v),
        "L": sum((e - o) ** 2 for e, o in v),
        "pairs": sum((e + o) ** 2 for e, o in v),
        "positive2": sum(max(0, o - e) ** 2 for e, o in v),
    }


def literal(m, actual):
    t = 3 * m // 4
    cap = 1 << (m - t)
    k = ss.old.intermediate.threshold(m)
    weights = Counter()
    for r in range(1 << t):
        y = r
        w = 0
        for i in range(1, t + 1):
            w += y & 1
            if 3**w < 1 << i:
                break
            y = (3 * y + 1) // 2 if y & 1 else y // 2
        else:
            weights[r] = w
    rows = list(brute(m))
    summary = actual["shells"][0]
    assert summary["N"] == len(rows) and summary["B"] == sum(hit for _, _, hit in rows)
    for j, key in [(1, "sumY"), (2, "sumZ")]:
        assert summary[key] == sum(row[j] for row, _, _ in rows) % (1 << 64)
    sizes = Counter(x[0] % (1 << t) for x, _, _ in rows)
    highs = Counter(x[0] % (1 << t) for x, _, hit in rows if hit)
    counts = Counter((w, sizes[r]) for r, w in weights.items())
    totals = Counter()
    for r, w in weights.items():
        totals[w, sizes[r]] += highs[r]
    assert counts == {
        (x["weight"], x["size"]): x["prefixes"] for x in actual["prefixes"]
    }
    assert totals == {(x["weight"], x["size"]): x["high"] for x in actual["prefixes"]}
    good = set()
    past = {}
    for (n, _, _), _, _ in rows:
        y = n
        w = 0
        ok = True
        for i in range(1, 4 * m + 1):
            w += y & 1
            y = (3 * y + 1) // 2 if y & 1 else y // 2
            if i == 2 * m:
                past[n] = w
            if i > 2 * m:
                ok &= 3 ** (100 * w) >= 1 << (100 * i - 74 * m)
        if (
            ok
            and 3 ** (100 * w) >= 1 << (400 * m - 49 * m)
            and sizes[n % (1 << t)] < cap
        ):
            good.add(n)
    assert actual["floor"] == [
        {
            "m": m,
            "good": len(good),
            "good_high": sum(n in good and h for (n, _, _), _, h in rows),
        }
    ]
    byz = defaultdict(Counter)
    for j in range(8):
        a, end = m * j // 4, m * (j + 1) // 4
        length = end - a
        pop = [(n, b, h) for (n, _, _), b, h in rows if sum(b[:a]) + 2 * m - a >= k]
        sparse = [v for v in pop if sizes[v[0] % (1 << t)] < cap]
        allwords = defaultdict(Counter)
        for n, b, h in pop:
            word = sum(x << i for i, x in enumerate(b[a:end]))
            c = allwords[word]
            c["n"] += 1
            c["high"] += h
            if sizes[n % (1 << t)] < cap:
                c["sparse"] += 1
                c["sparse_high"] += h
        for x in actual["words"]:
            if x["block"] == j:
                assert all(
                    x[key] == allwords[x["word"]][key]
                    for key in ("n", "high", "sparse", "sparse_high")
                )
        for v in actual["folded"]:
            if v["block"] != j:
                continue
            rev, d = v["reverse"], v["d"]
            full = defaultdict(lambda: defaultdict(lambda: [0, 0]))
            short = defaultdict(lambda: [0, 0])
            for n, b, _ in sparse:
                i = end - 1 - d if rev else a + d
                bits = b[i + 1 : end] if rev else b[a:i]
                c = sum(u << q for q, u in enumerate(bits))
                full[c][n % (1 << t)][b[i]] += 1
                short[c, n % (1 << (t - d))][b[i]] += 1
            assert all(v[k] == x for k, x in score(short).items())
            for z in actual["parents"]:
                if (z["block"], z["reverse"], z["d"]) != (j, rev, d):
                    continue
                hs = full[z["c"]]
                sc = score(hs)
                r = list(hs.values())
                sc.pop("positive2")
                sc.update(
                    odd=sum(o for e, o in r),
                    positive=sum(max(o - e, 0) for e, o in r),
                    marked=sum(e + o for e, o in r if 12 * o > 13 * e),
                    large=sum(e + o for e, o in r if e + o >= 16),
                    large_marked=sum(
                        e + o for e, o in r if e + o >= 16 and 12 * o > 13 * e
                    ),
                    peak=max((e + o for e, o in r), default=0),
                )
                assert all(z[k] == x for k, x in sc.items())
                for e, o in r:
                    byz[e + o].update(
                        {
                            "cells": 1,
                            "odd": o,
                            "L": (e - o) ** 2,
                            "positive": max(o - e, 0),
                            "marked": int(12 * o > 13 * e),
                            "strong": int(100000 * o > 52001 * (e + o)),
                        }
                    )
        for v in actual["quarters"]:
            if v["block"] != j:
                continue
            start = a + length * v["quarter"] // 4
            d = v["d"]
            q = defaultdict(lambda: [0, 0])
            for n, b, _ in sparse:
                if n in good:
                    q[
                        n % (1 << t),
                        past[n] + sum(b[:start]),
                        tuple(b[start : start + d]),
                    ][b[start + d]] += 1
            assert all(v[k] == x for k, x in score(q).items())
    assert set(byz) == {v["z"] for v in actual["sizes"]}
    for v in actual["sizes"]:
        assert byz[v["z"]] == Counter(
            {k: x for k, x in v.items() if k not in ("z", "m")}
        )
    # Independently reconstruct C_b and the exact scaled gap count.
    exact = defaultdict(Counter)
    for end in (0, 1):
        j = 7 * end
        off = j * m // 4
        l = (j + 1) * m // 4 - off
        a = off + (3 * l // 4 if end else 0)
        b = 2 * m + a
        d = off + l - 1 - a if end else m // 16 - 1
        cells = defaultdict(list)
        for (n, _, _), bits, _ in rows:
            if n not in good or sum(bits[:off]) + 2 * m - off < k:
                continue
            y = n
            c = r = 0
            for i in range(b):
                if y & 1:
                    c = 3 * c + (1 << i)
                    r += 1
                    y = (3 * y + 1) // 2
                else:
                    y //= 2
            x = n % (1 << t)
            assert 3**r * n + c == y << b
            label = ((8 * (3**r * x + c)) >> (b + d + 1)) % 8
            cells[x, r, label, y % (1 << d)].append((n >> t, bits[a + d]))
        for (_, r, _, _), cell in cells.items():
            scale = cap >> (len(cell) - 1).bit_length()
            for v, bit in cell:
                for u, b2 in cell:
                    exact[end, r, abs(v - u)].update(
                        {"count": 1, "same": int(bit == b2), "scaled": scale}
                    )
    assert len(exact) == len(actual["gaps"])
    for v in actual["gaps"]:
        assert all(
            v[key] == exact[v["end"], v["weight"], v["g"]][key]
            for key in ("count", "same", "scaled")
        )
    gaps.analyze(actual["gaps"])
    print("Every input and split agrees at", m)


def check_matching():
    # Independent optimum by minimum cut. A cut with source-side
    # positives A must keep all their negative neighbors on that side.
    for weights in itertools.product(range(-2, 3), repeat=5):
        pos = [i for i, w in enumerate(weights) if w > 0]
        neg = [i for i, w in enumerate(weights) if w < 0]
        dist = {i: abs(w) for i, w in enumerate(weights) if w}

        def sign(i, weights=weights):
            return 1 if weights[i] > 0 else -1

        for radius in range(5):
            best = sum(dist.values())
            for mask in range(1 << len(pos)):
                a = {i for j, i in enumerate(pos) if mask >> j & 1}
                cost = sum(dist[i] for i in pos if i not in a)
                cost += sum(
                    dist[j] for j in neg if any(abs(i - j) <= radius for i in a)
                )
                best = min(best, cost)
            assert gaps.transport(dist, sign, radius) == 2 * best
    print("Greedy matching agrees with 15,625 minimum cuts.")


def tables(data):
    old = {
        (x["m"], x["block"], x["word"]): (x["n"], x["high"])
        for x in ss.old.load("words")
        if x["m"] in ss.SHELLS
    }
    assert old == {
        (x["m"], x["block"], x["word"]): (x["n"], x["high"])
        for x in data["words"]
        if x["m"] != 24
    }
    old_shell = {z["m"]: z for z in ss.old.load("shells")}
    print("Earlier word cells matched", len(old))
    for s in data["shells"]:
        m, t = s["m"], s["t"]
        if m in old_shell:
            assert all(s[k] == x for k, x in old_shell[m].items())
        rows = {k: [x for x in v if x["m"] == m] for k, v in data.items()}
        f = rows["prefixes"]
        assert sum(x["size"] * x["prefixes"] for x in f) == s["N"]
        assert sum(x["high"] for x in f) == s["B"]
        # The running minimum is tested at every time of a prefix.
        dyn = {0: 1}
        for i in range(1, t + 1):
            dyn = {
                w: dyn.get(w, 0) + dyn.get(w - 1, 0)
                for w in range(i + 1)
                if 3**w >= 1 << i
            }
        assert dyn == {
            w: sum(v["prefixes"] for v in f if v["weight"] == w) for w in dyn
        }
        assert max(x["size"] for x in f) < 1 << (m - t)
        p = rows["parents"]
        sizes = rows["sizes"]
        for a, b in (
            ("votes", lambda x: x["cells"] * x["z"]),
            ("cells", lambda x: x["cells"]),
            ("L", lambda x: x["L"]),
            ("odd", lambda x: x["odd"]),
            ("positive", lambda x: x["positive"]),
            ("pairs", lambda x: x["cells"] * x["z"] ** 2),
            ("marked", lambda x: x["marked"] * x["z"]),
        ):
            assert sum(x[a] for x in p) == sum(b(x) for x in sizes)
        for j in range(8):
            words = [x for x in rows["words"] if x["block"] == j]
            l = m * (j + 1) // 4 - m * j // 4
            assert len(words) == 1 << l
            assert sum(x["high"] for x in words) == s["B"]
            for rev in range(2):
                prev = None
                for d in range((l + rev) // 2):
                    part = [
                        x
                        for x in p
                        if (x["block"], x["reverse"], x["d"]) == (j, rev, d)
                    ]
                    assert len(part) == 1 << d
                    pairs = sum(x["pairs"] for x in part)
                    local = sum(x["L"] for x in part)
                    if prev is not None:
                        assert pairs == prev
                    assert (local + pairs) % 2 == 0
                    prev = (local + pairs) // 2
                    for y in part:
                        a = l - d if rev else 0
                        i = l - d - 1 if rev else d
                        matches = [
                            x for x in words if (x["word"] >> a) % (1 << d) == y["c"]
                        ]
                        assert y["votes"] == sum(x["sparse"] for x in matches)
                        assert y["odd"] == sum(
                            x["sparse"] for x in matches if x["word"] >> i & 1
                        )
                    v = next(
                        z
                        for z in rows["folded"]
                        if (z["block"], z["reverse"], z["d"]) == (j, rev, d)
                    )
                    assert v["votes"] == sum(y["votes"] for y in part)
                    assert v["L"] <= local * (1 << d)
                    if d == 0:
                        assert v["L"] == local
            for q in range(4):
                arr = [
                    x for x in rows["quarters"] if x["block"] == j and x["quarter"] == q
                ]
                assert len(arr) == l * (q + 1) // 4 - l * q // 4
                for x, y in itertools.pairwise(arr):
                    assert (
                        x["votes"] == y["votes"]
                        and x["pairs"] + x["L"] == 2 * y["pairs"]
                    )
    match = gaps.analyze(data["gaps"])
    assert match == ss.load("matching")
    for m in ss.SHELLS:
        for end in (0, 1):
            q = next(
                z
                for z in data["quarters"]
                if (z["m"], z["block"], z["quarter"]) == (m, 7 * end, 3 * end)
            )
            checks = [v for v in match if v["m"] == m and v["end"] == end]
            assert sum(v["rows"] for v in checks) == q["votes"]
            assert sum(v["total"] for v in checks) <= q["votes"] * (
                1 << (m - 3 * m // 4)
            )
    print(
        "Phase and parity checks passed for",
        sum(x["count"] for x in data["gaps"]),
        "ordered incidences.",
    )
    summary, blocks = ss.summarize(data)
    assert ss.load("summary") == summary and ss.load("blocks") == blocks
    assert ss.evaluate(summary, blocks) == [True] * 5


if __name__ == "__main__":
    constants()
    check_matching()
    small = ss.run([16, 19])
    for m in (16, 19):
        literal(m, {k: [x for x in rows if x["m"] == m] for k, rows in small.items()})
    tables({k: ss.load(k) for k in ss.COLUMNS})
