"""Independent count checks and constants for repeated split tests."""

import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory

import parity_split_scores as scores
import parity_splits as p
from check_exceptional import brute
from check_shared import PL, PU, entropy, logs


def constants():
    # Direct natural log 2 enclosure by the atanh series and a geometric tail.
    lo = 2 * sum(F(1, 3) ** (2 * i + 1) / (2 * i + 1) for i in range(20))
    hi = lo + F(1, 3) ** 40
    assert F(".69314") < lo < hi < F(".69315")
    assert 1 / logs(3)[1] > PL and 1 / logs(3)[0] < PU
    theta = 2 * PL - F(".7")
    assert theta - F(".52001") - F(".47999") * F(".08") > F(".0034")
    assert 2 * F(".0034") ** 2 / hi / 4 > F(".00000833")
    assert F(".79193428") - F(".791") > F(".00093")
    assert F(".47") * F(".933472") + F(".11") < F(".551")
    assert F(".74") * F(".933472") == F(".69076928")
    assert F(".69076928") + F(".02") < F(".711")
    assert F(".49") + F(".25") == F(".74")
    assert 2 + 2 * theta * logs(3)[0] - 4 > F("-.219")
    assert F(".00001") * 100000 > F(".48")
    assert F(".2496") < F(".4996") ** 2
    assert F(".035") * F(".0002") / hi - F(".000006") > F(".000004")
    assert theta - F(".52001") - F(".48") * F(".044") - F(".0007") > F(".020")
    assert 8 * F(".02") ** 2 / hi > F(".004616")
    assert 2 * F(".0007") ** 2 / hi / 12 > F(".000000117")
    assert (F(".004616") - F(".0046")) / 12 > F(".000000117")
    assert F(".72") - (1 - F(".497") * logs(3)[0]) * F("3.28") > F(".023")
    assert F(".078") * (1 - entropy(F(".503"), 0)) > 40 * F(".000000035")
    assert F(".000012") / 4 - 40 * F(".000000035") > F(".000000035")
    assert F(".79193428") - F(".24") + F(".0046") / 4 == F(".55308428")
    assert F(".79193428") - F(".12") + F(".0046") / 8 == F(".67250928")
    assert F(".0000014") / 8 == F(".000000175")
    assert 2 * PL - 1 - F(".003") * F("1.28") > F(".258")
    assert F(".25") + F(".75") * entropy(F(".844"), 0) < F(".71850")
    assert F(".25") + F(".75") * entropy(F(".86"), 1) > F(".68817")
    assert F(".645") + F("1.25") / 2 - F(".003") > 2 * PU
    print("Analytic margins passed.")


def reference(hist, ell):
    # Work only with occupied words. Recompute both trees from explicit sets
    # of original positions, keeping multiplicities and the high subset.
    read = (24 * ell + 24) // 25
    k = (ell + 24) // 25

    def passes(a, b):
        return 12 * b > 13 * a

    ages = {}
    for x in hist:
        ages[x] = [[0] * 5 for _ in range(2)]
    for q, order in enumerate((range(ell), range(ell - 1, -1, -1))):
        mask = 0
        for d, i in enumerate(list(order)[:read]):
            b = 1 << i
            c = Counter()
            for x, (n, h) in hist.items():
                c[x & (mask | b)] += n
            for x in hist:
                a, o = c[x & mask], c[(x & mask) | b]
                v = ages[x][q]
                v[0] += passes(a, o)
                v[1] += d < 17 and passes(a, o)
                v[2] += passes(a - int(not (x & b)), o - int(bool(x & b)))
                v[3] += passes(a, o - 1)
                v[4] += passes(a, o - 8)
            mask |= b
    greedy = {}

    def split(group, bits, marks):
        if not group:
            return
        if len(bits) == ell - read:
            for x in group:
                greedy[x] = marks
            return
        mass = sum(hist[x][0] for x in group)
        val, i = min((sum(hist[x][0] for x in group if x & (1 << i)), i) for i in bits)
        new = [a + passes(mass - val, val - cut) for a, cut in zip(marks, (0, 1, 8))]
        for bit in (0, 1):
            split([x for x in group if x >> i & 1 == bit], bits - {i}, new)

    split(list(hist), set(range(ell)), [0] * 3)
    joint = Counter()
    adap = Counter()
    overlap = Counter()
    for x, t in hist.items():
        l, r = ages[x]
        for col, n in zip(("n", "high"), t):
            for mode in range(3):
                joint[mode, l[mode], r[mode], col] += n
            for i, (cut, d) in enumerate(((0, 0), (1, 3), (8, 4))):
                adap[cut, greedy[x][i], int(min(l[d], r[d]) >= k), col] += n
            if min(l[0], r[0], l[2], r[2]) >= k:
                overlap[col] += n
    return joint, adap, overlap


def verify_words(d, extra=None):
    words = p.grouped(d["words"])
    joint = p.grouped(d["joint"])
    greedy = p.grouped(d["adaptive"])
    for c in d["common"]:
        key = c["m"], c["block"]
        if key[1] >= 8:
            if not extra:
                continue
            hist = extra[key[1]]
        else:
            r = words[key]
            assert [v["word"] for v in r] == list(range(2 ** c["length"]))
            hist = {v["word"]: (v["n"], v["high"]) for v in r if v["n"]}
        assert sum(v[0] for v in hist.values()) == c["eligible"]
        a, b, o = reference(hist, c["length"])
        for rows, cols, ref in [
            (joint[key], ("mode", "forward", "reverse"), a),
            (greedy[key], ("erase", "greedy", "both"), b),
        ]:
            got = Counter()
            for r in rows:
                for col in ("n", "high"):
                    got[tuple(r[k] for k in cols) + (col,)] += r[col]
            assert ref == got, key
        assert (c["shared"], c["shared_high"]) == (o["n"], o["high"])


def verify_literal():
    m = 17
    rows = list(brute(m))
    with TemporaryDirectory(dir=p.BUILD) as tmp:
        prefix = Path(tmp) / "literal"
        p.run(m, prefix, force=True)
        d = p.readout(prefix)
    s = d["shells"][0]
    assert s["N"] == len(rows) and s["B"] == sum(v[2] for v in rows)
    for col, index in (("sumY", 1), ("sumZ", 2)):
        assert s[col] == sum(v[0][index] for v in rows) % (1 << 64)
    extra = {}
    for j in range(10):
        a, b = (
            (m * j // 4, m * (j + 1) // 4)
            if j < 8
            else ((0, 26) if j == 8 else (2 * m - 26, 2 * m))
        )
        counts = Counter()
        high = Counter()
        for _, bits, hit in rows:
            if sum(bits[:a]) + 2 * m - a < p.intermediate.threshold(m):
                continue
            x = sum(1 << i for i, v in enumerate(bits[a:b]) if v)
            counts[x] += 1
            high[x] += hit
        if j < 8:
            for w in d["words"]:
                if w["block"] == j:
                    x = w["word"]
                    assert (w["n"], w["high"]) == (counts[x], high[x])
        else:
            extra[j] = {x: (v, high[x]) for x, v in counts.items()}
    verify_words(d, extra)
    print(
        "All m=17 inputs, both 26-bit windows, both directions, adaptive paths and high counts agree."
    )


def verify_energies(data, levels):
    printed = {
        26: (4581, 12180),
        30: (2831, 4812),
        34: (2285, 4845),
        38: (2023, 3110),
        42: (2038, 3409),
    }
    sizes = {(x["m"], x["block"]): x["eligible"] for x in data["common"]}
    for m in p.SHELLS:
        whole, early = [], []
        for j in range(8):
            n = sizes[m, j]
            sides = []
            for rev in (0, 1):
                rows = [w for w in levels[m, j] if w["reverse"] == rev]
                half = (rows[0]["length"] + rev) // 2
                take = (24 * half + 24) // 25
                a = [F(w["detail"], n) for w in rows]
                sides.append(max(a))
                early.append(max(a[:take]))
            whole.append(min(sides))
        pair = max(whole), max(early)
        print(m, "pair estimates (whole, half)", *(round(float(x), 6) for x in pair))
        if m in printed:
            assert tuple(round(1000 * x) for x in pair) == printed[m]


def verify_tables():
    d = {k: p.load(k) for k in p.HEADERS}
    assert [x["m"] for x in d["shells"]] == list(p.SHELLS)
    assert [(x["m"], x["block"]) for x in d["common"]] == [
        (m, j) for m in p.SHELLS for j in range(10 if m in p.LONG else 8)
    ]
    old = {}
    with (p.BASE / "data/intermediate_local.csv").open() as f:
        for z in csv.DictReader(f):
            if int(z["m"]) in p.SHELLS:
                old[int(z["m"]), int(z["block"]), int(z["word"])] = int(z["viable"])
    assert old == {
        (v["m"], v["block"], v["word"]): v["n"]
        for v in d["words"]
        if v["m"] in (30, 32, 36, 38, 40)
    }
    print("Matching cells from the earlier study verified:", len(old))
    verify_words(d)
    print("Independent counts for the 72 original windows agree.")
    levels = p.grouped(d["levels"])
    joint = p.grouped(d["joint"])
    for s in d["common"]:
        key = s["m"], s["block"]
        v = s["eligible"]
        r = (24 * s["length"] + 24) // 25
        end = []
        for i, side in enumerate(("forward", "reverse")):
            t = [a for a in levels[key] if a["reverse"] == i]
            assert [a["level"] for a in t] == list(range(1, r + 1))
            sq = v * v
            for a in t:
                assert sq == a["parent_sq"]
                assert 0 <= a["detail"] <= sq
                assert 0 <= a["positive"] <= a["nodes"] <= min(v, 2 ** (a["level"] - 1))
                assert 0 <= a["odd_above"] <= a["above"] <= v and 0 <= a["loo"] <= v
                if a["above"]:
                    assert 25 * a["odd_above"] > 13 * a["above"]
                assert (a["detail"] + sq) % 2 == 0
                sq = (a["detail"] + sq) // 2
            end.append(sq)
            for u, col, take in [(0, "above", r), (1, "above", 17), (2, "loo", r)]:
                assert sum(a[col] for a in t[:take]) == sum(
                    a[side] * a["n"] for a in joint[key] if a["mode"] == u
                )
        if r == s["length"]:
            assert end[0] == end[1]
    verify_energies(d, levels)
    values = scores.compute(d)
    assert values == p.load("scores")
    for v in values:
        assert 0 <= v["three"] <= v["two"] <= min(v["forward"], v["reverse"])
        assert v["three"] <= v["adaptive"]
    summary = p.summarize(d)
    assert p.load("summary") == summary
    for v in summary:
        assert v["shared"] <= min(v["full_both"], v["loo_both"])
        assert v["full_both"] >= v["cut1_both"] >= v["cut8_both"]
        for key in ("greedy", "three"):
            assert v["cut0_" + key] >= v["cut1_" + key] >= v["cut8_" + key]
    assert p.evaluate(summary) == [True, True, True, False, False]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--literal-only", action="store_true")
    args = parser.parse_args()
    constants()
    verify_literal()
    if not args.literal_only:
        verify_tables()
