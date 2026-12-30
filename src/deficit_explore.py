"""Post-registration diagnostics. All decisions use integers or fractions."""

from collections import Counter
from fractions import Fraction as F
from itertools import groupby
from math import comb

from deficit_sample import SHELLS, load, save
from deficit_tests import deficient, geometry, measure


def opportunities(m, r):
    t = 3 * m // 4
    L = 1 << (m - t)
    D = 2 * m + 1 - t
    p = 3**r
    masks = [0] * 4
    for j in range(L):
        a = (-p * (L + j) >> (D - 3)) & 3
        masks[a] |= 1 << j
    return [sum((u & (u >> g)).bit_count() for u in masks) for g in range(L)]


def exposure(samples, gaps):
    lookup = {(s["m"], s["fold"]): s for s in samples}
    data = {k: list(z) for k, z in groupby(gaps, key=lambda v: (v["m"], v["fold"]))}
    rows = []
    for m in SHELLS:
        r = lookup[m, 0]["r"]
        geo = geometry(m, r)
        signs, _, links, _ = geo
        J = opportunities(m, r)
        assert all(g in signs for g in range(1, len(J)) if J[g])
        fold = [measure(lookup[m, i], data[m, i], geo) for i in (0, 1)]
        rates = []
        for _, w, _, _ in fold:
            assert all(J[g] for g in w)
            rates.append(Counter({g: F(w[g], J[g]) for g in w}))
        for i, (_, w, eligible, H) in enumerate(fold):
            usable = {g for g in eligible if all(J[h] for h in links[g])}
            model = {g for g in usable if deficient(J, g, links[g])}
            A, B = [
                {g for g in usable if deficient(q, g, links[g])}
                for q in (rates[i], rates[1 - i])
            ]
            stable = {g for g in H if deficient(fold[1 - i][1], g, links[g])}
            shifts = Counter(
                h - g
                for g in H
                for h in links[g]
                if all(5000 * f[1][h] < 4993 * f[1][g] for f in fold)
            )
            k = max(sorted(shifts), key=shifts.get, default=0)
            top = {
                g
                for g in H
                if g + k in links[g]
                and all(5000 * f[1][g + k] < 4993 * f[1][g] for f in fold)
            }

            def total(gs):
                return sum(w[g] for g in gs)

            rows.append(
                dict(
                    m=m,
                    fold=i,
                    eligible=total(eligible),
                    usable=total(usable),
                    H=total(H & usable),
                    exposure_H=total(model),
                    explained=total(H & model),
                    agree=total(usable - (H ^ model)),
                    adjusted=total(A),
                    adjusted_stable=total(A & B),
                    raw_adjusted=total(A & H),
                    all_stable=total(stable & A & B),
                    shift=k,
                    edges=len(top),
                    exposure_edges=sum(5000 * J[g + k] < 4993 * J[g] for g in top),
                    adjusted_edges=sum(
                        all(5000 * q[g + k] < 4993 * q[g] for q in rates) for g in top
                    ),
                )
            )
    return rows


def goal(m):
    return next(k for k in range(2 * m + 1) if 3 ** (5 * k + 7 * m) >= 1 << (20 * m))


def kernel(n, k, p, q):
    # Multiply the final telescope by q^n.
    probs = [p**j for j in range(n + 1)]
    tails = [(q - p) ** j for j in range(n + 1)]
    units = [q**i for i in range(n + 1)]
    base = sum(comb(n, j) * probs[j] * tails[n - j] for j in range(k, n + 1))
    weights = {}
    for i in range(n):
        t = n - i - 1
        for a in range(i + 1):
            j = k - a - 1
            if 0 <= j <= t:
                weights[i, a] = units[i] * comb(t, j) * probs[j] * tails[t - j]
    return base, weights


def flows(samples, data):
    lookup = {(s["m"], s["fold"]): s for s in samples}
    rows = []
    for (m, fold), group in groupby(data, key=lambda v: (v["m"], v["fold"])):
        raw = list(group)
        s = lookup[m, fold]
        k = goal(m)
        n = 2 * m
        for good in (0, 1):
            key = "good_" if good else ""
            moves = {
                (v["u"], v["i"], v["a"]): (v[key + "even"], v[key + "odd"]) for v in raw
            }
            assert len(moves) == len(raw)
            # Reconstruct the marginals from the actual edges.
            arrived = Counter()
            for (u, i, a), (e, o) in moves.items():
                arrived[u, i + 1, a] += e
                arrived[u, i + 1, a + 1] += o
            assert all(
                sum(moves.get((u, i, a), (0, 0))) == z
                for (u, i, a), z in arrived.items()
                if i < n
            )
            assert all(
                not i or arrived[u, i, a] == e + o
                for (u, i, a), (e, o) in moves.items()
            )
            total = sum(e + o for (_, i, _), (e, o) in moves.items() if not i)
            high = sum(v for (_, i, a), v in arrived.items() if i == n and a >= k)
            if not good:
                assert total == s["n"] and high == s["high"]
            else:
                assert moves[s["r"], 0, 0] == (s["good"] - s["odd"], s["odd"])
            for p, q in [(1, 2), (11, 20), (14, 25)]:
                base, weights = kernel(n, k, p, q)
                pos = neg = 0
                per_time = Counter()
                for (_, i, a), (e, o) in moves.items():
                    v = (q * o - p * (o + e)) * weights.get((i, a), 0)
                    pos += max(v, 0)
                    neg += max(-v, 0)
                    per_time[i] += v
                assert base * total + pos - neg == high * q**n
                rows.append(
                    dict(
                        m=m,
                        fold=fold,
                        good=good,
                        p=p,
                        q=q,
                        k=k,
                        total=total,
                        high=high,
                        unit=q**n,
                        base=base,
                        pos=pos,
                        neg=neg,
                        time_pos=sum(max(v, 0) for v in per_time.values()),
                    )
                )
    return rows


if __name__ == "__main__":
    samples = load("sample")
    x = exposure(samples, load("gap"))
    save("exposure", x)
    for row in x:
        if u := row["usable"]:
            print(
                row["m"],
                row["fold"],
                row["eligible"] == u,
                [round(row[k] / u, 5) for k in list(row)[4:12]],
                list(row.values())[12:],
            )
    f = flows(samples, load("flow"))
    save("balance", f)
    for v in f:
        if not v["fold"]:
            print(
                v["m"],
                v["good"],
                v["p"] / v["q"],
                v["k"],
                [
                    round(v[k] / v["unit"] / (1 if k == "base" else v["total"]), 7)
                    for k in ("base", "pos", "neg", "time_pos")
                ],
                round(v["high"] / v["total"], 7),
            )
