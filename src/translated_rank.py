"""Exploratory support, triangular windows and deterministic rank comparisons."""

from collections import Counter
from itertools import groupby

import translated_gaps as tg

SUPPORT = (0, 200, 250, 300, 325, 350, 375, 400, 425, 450, 475, 500, 525, 534)


def band(m):
    return 1 << ((30 * m + 999) // 1000), 1 << ((40 * m + 999) // 1000)


def candidates(m, b, r):
    L = 1 << (m - 3 * m // 4)
    P, _S = band(m)
    K = L // P
    q = 1 << (b + 1 - 3 * m // 4)
    p = pow(3, r, q)
    for j in range(P):
        plus = []
        minus = []
        for g in range(max(1, j * K), (j + 1) * K):
            u = p * g % q
            plus_u = (u + q // 2) % q - q // 2
            minus_u = u - q // 2
            if abs(plus_u) < q // 8:
                plus.append((plus_u, g))
            if abs(minus_u) < q // 8:
                minus.append((minus_u, g))
        yield sorted(plus), sorted(minus)


def rank(key, rows):
    m, b, r = key
    P, S = band(m)
    L = 1 << (m - 3 * m // 4)
    q = 1 << (b + 1 - 3 * m // 4)
    p = pow(3, r, q)
    f = {g: v for _, _, _, g, n, s, v, d in rows if g}
    z = sum(f.values())
    exists = linked = flow = signed = surplus = neg = invalid = edges = total = 0
    unique = set()
    seen = set()
    for plus, minus in candidates(*key):
        seen.update(g for u, g in plus + minus)
        total += len(plus) + len(minus)
        for i, (u, g) in enumerate(plus):
            for v, h in minus[i : i + S]:
                if abs(u - v) > q // 16:
                    invalid += 1
                    continue
                assert abs(p * (g - h) % q - q // 2) == abs(u - v)
                assert abs(g - h) < L // P
                edges += 1
                unique.add(g - h)
                a = f.get(g, 0)
                bval = f.get(h, 0)
                exists += a + bval
                if a and bval:
                    linked += a + bval
                flow += 2 * min(a, bval)
                signed += a - bval
                surplus += max(0, a - bval)
                neg += max(0, bval - a)
    assert seen.issuperset(f) and flow <= linked <= exists <= S * z
    assert surplus - neg == signed and exists - flow == surplus + neg
    exact = sum((1 if s else -1) * v for _, _, _, g, n, s, v, d in rows if g)
    assert abs(signed - S * exact) <= S * z - exists
    return {
        "m": m,
        "b": b,
        "r": r,
        "P": P,
        "S": S,
        "slots": total * S,
        "edges": edges,
        "rejected": invalid,
        "shifts": len(unique),
        "budget": S * z,
        "covered": exists,
        "populated": linked,
        "matched": flow,
        "signed": signed,
        "positive": surplus,
        "negative": neg,
    }


def allowance():
    result = []
    for m, groups in groupby(tg.load("classes"), lambda x: x["m"]):
        byblock = [Counter() for _ in range(9)]
        for row in groups:
            for acc in [byblock[tg.block(m, row["b"])], byblock[8]]:
                off = row["off"]
                signed = row["signed"]
                acc["off"] += off
                acc["signed"] += signed
                acc["positive"] += max(0, signed)
                acc["excess1250"] += max(0, 1250 * signed - 7 * off)
                acc["defect1250"] += max(0, 1250 * (off - row["allowed"]) - 7 * off)
                if 1250 * signed > 7 * off:
                    acc["bad_mass"] += off
                    acc["bad_count"] += 1
        for j, acc in enumerate(byblock):
            result.append(
                {
                    "m": m,
                    "block": j,
                    **{
                        k: acc[k]
                        for k in (
                            "off",
                            "signed",
                            "positive",
                            "excess1250",
                            "defect1250",
                            "bad_mass",
                            "bad_count",
                        )
                    },
                }
            )
    return result


def diagnostics():
    ranks = []
    sensitivity = {}
    arc = {}
    for key, data in groupby(tg.raw_data(), key=lambda z: z[:3]):
        m, b, r = key
        rows = list(data)
        ranks.append(rank(key, rows))
        t = 3 * m // 4
        q = 1 << (b + 1 - t)
        p = pow(3, r, q)
        good = [
            (g, d, 1 if s else -1, v)
            for _, _, _, g, n, s, v, d in rows
            if g > tg.threshold(71, m)
        ]
        tall = max([d for g, d, sign, v in good], default=0)
        for exponent in SUPPORT:
            cutoff = tg.threshold(exponent, m)
            current = sensitivity.setdefault(
                (m, exponent),
                {
                    "m": m,
                    "per_mille": exponent,
                    "cut": cutoff,
                    "peak": 0,
                    "b": 0,
                    "r": 0,
                    "g": 0,
                    "kept": 0,
                    "weight": 0,
                    "positive": 0,
                    "negative": 0,
                },
            )
            if tall > current["peak"]:
                current.update(
                    peak=tall, b=b, r=r, g=next(x[0] for x in good if x[1] == tall)
                )
            if tall <= cutoff:
                continue
            weight = signed = kept = 0
            for g, d, sign, v in good:
                if d > cutoff:
                    weight += v
                    signed += v * sign
                    kept += 1
            current["kept"] += kept
            current["weight"] += weight
            current["positive"] += max(signed, 0)
            current["negative"] += max(-signed, 0)
        # Exact triangular integrals. Use the largest common exponent
        # denominator for all weights in a shell.
        for ell in (4, 5, 6, 7):
            denom = 1 << (4 * m - t)
            d = arc.setdefault(
                (m, ell),
                {
                    "m": m,
                    "bits": ell,
                    "denom": denom,
                    "diag": 0,
                    "off": 0,
                    "positive": 0,
                    "negative": 0,
                    "matched": 0,
                    "energy": 0,
                },
            )
            signed = mass = diag = 0
            for _, _, _, g, n, s, v, _ in rows:
                a = p * g % q
                x = min(a, q - a, abs(a - q // 2))
                amount = v * max(q - (x << ell), 0) * (denom // q)
                if not g:
                    diag += amount
                else:
                    mass += amount
                    signed += amount if s else -amount
            assert diag + signed >= 0
            assert (diag + signed) * ((1 << (ell - 3)) + 1) >= denom * sum(
                (1 if s else -1) * v for _, _, _, g, n, s, v, _ in rows
            )
            d["diag"] += diag
            d["off"] += mass
            d["positive"] += max(signed, 0)
            d["negative"] += max(-signed, 0)
            d["matched"] += mass - abs(signed)
            d["energy"] += diag + signed
    return {
        "allowance": allowance(),
        "rank": ranks,
        "support": list(sensitivity.values()),
        "windows": list(arc.values()),
    }


def report(out):
    for m, data in groupby(out["rank"], lambda z: z["m"]):
        t = Counter()
        for v in data:
            t.update(v)
        print(
            m,
            "rank",
            *(
                round(t[k] / t["budget"], 8)
                for k in ["covered", "populated", "matched", "positive", "negative"]
            ),
        )
    totals = {r["m"]: r["off"] for r in tg.load("summary")}
    for x in out["support"]:
        m = x["m"]
        if x["per_mille"] in [0, 300, 350, 400, 450, 534]:
            print(
                m,
                x["per_mille"],
                x["peak"],
                x["kept"],
                round(x["weight"] / totals[m], 8),
                round(x["positive"] / totals[m], 8),
            )
    for x in out["windows"]:
        if x["bits"] == 4 or x["m"] == 38:
            print(
                x["m"],
                x["bits"],
                *(
                    round(x[k] / x["off"], 8)
                    for k in ["matched", "positive", "negative"]
                ),
            )


if __name__ == "__main__":
    out = diagnostics()
    for k, v in out.items():
        tg.save(k, v)
    report(out)
