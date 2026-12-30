"""Frozen rank, support, and fold comparisons from registration 3042e14."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import groupby

from deficit_sample import SHELLS, load, save
from translated_gaps import threshold
from translated_residues import signature

ERROR = F(23, 2000)


@cache
def minimum(m, R, n, certified):
    """First observed count giving a strictly admissible support estimate."""
    d = ERROR if certified else F(0)
    target = (1 << (267 * m)) * (n * d.denominator) ** 500
    a, b = 0, n + 1
    while a + 1 < b:
        mid = (a + b) // 2
        num = R * (mid * d.denominator - d.numerator * n)
        if num > 0 and num**500 > target:
            b = mid
        else:
            a = mid
    return b


def geometry(m, r):
    t = 3 * m // 4
    L = 1 << (m - t)
    P = 1 << ((4 * m + 999) // 1000)
    S = 1 << ((40 * m + 999) // 1000)
    Q = 6 ** ((m + 99) // 100)
    q = 1 << (2 * m + 1 - t)
    p = pow(3, r, q)
    strata = defaultdict(lambda: ([], []))
    signs = {}
    for g in range(1, L):
        y = g * p % q
        u = (y + q // 4) % (q // 2) - q // 4
        if abs(u) >= q // 8:
            continue
        minus = y > q // 4 and y < 3 * q // 4
        signs[g] = -1 if minus else 1
        i, j, _ = signature(g)
        A = 2**i * 3**j
        if A <= threshold(180, m):
            key = g // (L // P), A, (g // A) % (6 * Q)
            strata[key][minus].append((u, g))
    full = {}
    left = {}
    valid = set()
    for plus, neg in strata.values():
        plus.sort()
        neg.sort()
        for i, (u, g) in enumerate(plus):
            valid.add(g)
            for target, part in [
                (full, neg[i : i + S]),
                (left, neg[max(0, i + 1 - S) : i + 1]),
            ]:
                if len(part) == S and all(abs(u - v) <= q // 16 for v, h in part):
                    target[g] = tuple(h for _, h in part)
    return signs, valid, full, left


def measure(s, rows, geom):
    m = s["m"]
    L = 1 << (m - 3 * m // 4)
    signs, valid, full, left = geom
    v = Counter({x["g"]: x["scaled"] for x in rows})
    d = Counter({x["g"]: x["support"] for x in rows})
    assert len(v) == len(rows) and sum(v.values()) == s["off"]
    assert all(x["same"] == x["count"] * (signs[x["g"]] == 1) for x in rows)
    c = threshold(71, m)
    f = minimum(m, s["R"], s["draws"], False)
    safe = minimum(m, s["R"], s["draws"], True)
    broad = {g for g in v if signs[g] > 0 and g > c}
    base = {
        g for g in valid if g > c and d[g] >= f and v[g] and v[g] * 1000 * L >= s["off"]
    }
    eligible = base & full.keys()
    H = {g for g in eligible if deficient(v, g, full[g])}

    def total(gs):
        return sum(v[g] for g in gs)

    rev = base & left.keys()
    rare = {g for g in rev if deficient(v, g, left[g])}
    both = eligible & rev
    peak = max(broad, key=lambda g: (d[g], -g), default=0)
    rec = {
        "m": m,
        "fold": s["fold"],
        "draws": s["draws"],
        "R": s["R"],
        "off": s["off"],
        "min_draws": f,
        "lower_min": safe,
        "peak_g": peak,
        "peak_draws": d[peak],
        "cert": sum(d[g] >= safe for g in broad),
        "above": sum(d[g] >= f for g in broad),
        "base": len(base),
        "base_w": total(base),
        "F": len(eligible),
        "F_w": total(eligible),
        "H": len(H),
        "H_w": total(H),
        "rev_F": total(rev),
        "rev_H": total(rare),
        "both": total(both),
        "either_H": total(both & (rare | H)),
        "both_H": total(rare & H),
        "signed": sum(signs[g] * v[g] for g in v),
    }
    return rec, v, eligible, H


def deficient(v, g, partners):
    return 2500 * sum(v[h] for h in partners) < 2493 * len(partners) * v[g]


def analysis(samples, gaps):
    lookup = {(s["m"], s["fold"]): s for s in samples}
    data = {k: list(z) for k, z in groupby(gaps, key=lambda v: (v["m"], v["fold"]))}
    results, replication, events, shifts = [], [], [], []
    for m in SHELLS:
        geo = geometry(m, lookup[m, 0]["r"])
        a, b = [measure(lookup[m, i], data[m, i], geo) for i in (0, 1)]
        results.extend([a[0], b[0]])
        w0, w1 = a[1], b[1]
        recurring = Counter()
        stable = mass = 0
        for g in sorted(a[3]):
            partners = geo[2][g]
            hit = deficient(w1, g, partners)
            stable += hit
            mass += hit * w0[g]
            n = 0
            for h in partners:
                if 5000 * w0[h] < 4993 * w0[g] and 5000 * w1[h] < 4993 * w1[g]:
                    recurring[h - g] += 1
                    n += 1
            events.append(
                {
                    "m": m,
                    "g": g,
                    "w0": w0[g],
                    "w1": w1[g],
                    "sum0": sum(w0[h] for h in partners),
                    "sum1": sum(w1[h] for h in partners),
                    "S": len(partners),
                    "persistent": int(hit),
                    "common": n,
                    "partners": " ".join(map(str, partners)),
                }
            )
        for k, v in sorted(recurring.items()):
            shifts.append({"m": m, "k": k, "gaps": v})
        best = max(sorted(recurring), key=recurring.get, default=0)
        replication.append(
            {
                "m": m,
                "H": len(a[3]),
                "H_w": a[0]["H_w"],
                "stable": stable,
                "stable_w": mass,
                "full_both": len(a[3] & b[3]),
                "best": best,
                "gaps": recurring[best],
                "shifts": len(recurring),
            }
        )
    return {
        "tests": results,
        "replication": replication,
        "events": events,
        "shifts": shifts,
    }


def score(out):
    rows = out["tests"]
    x = out["replication"]
    tests = [
        all(y["cert"] for y in rows if y["m"] >= 56),
        all(y["F_w"] * 10 > y["off"] for y in rows if y["m"] == 60),
        all(
            y["F_w"] < 4 * y["H_w"] and 20 * y["H_w"] < 17 * y["F_w"]
            for y in rows
            if y["m"] == 60
        ),
        all(20 * y["stable_w"] > 11 * y["H_w"] for y in x if y["m"] >= 56),
        x[-1]["gaps"] >= 3,
    ]
    if any(not y["off"] for y in rows if y["m"] == 60):
        tests[1] = None
    if any(not y["F_w"] for y in rows if y["m"] == 60):
        tests[2] = None
    if any(not y["H_w"] for y in x if y["m"] >= 56):
        tests[3] = None
    return tests


if __name__ == "__main__":
    out = analysis(load("sample"), load("gap"))
    for name, x in out.items():
        if x:
            save(name, x)
    for x in out["tests"]:
        print(
            x["m"],
            x["fold"],
            x["peak_draws"],
            x["min_draws"],
            x["lower_min"],
            x["cert"],
            x["base"],
            x["F"],
            x["H"],
            x["F_w"] / x["off"],
            x["H_w"] / max(1, x["F_w"]),
            x["signed"] / x["off"],
        )
    for x in out["replication"]:
        print(x, x["stable_w"] / max(1, x["H_w"]))
    print("Registered", score(out))
