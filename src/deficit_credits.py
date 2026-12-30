"""Exact debit and credit terms for the original forward ranks. Post-registration."""

from collections import Counter
from itertools import groupby

from deficit_sample import load, save
from deficit_tests import geometry, measure, threshold


def credits(samples, gaps):
    lookup = {(s["m"], s["fold"]): s for s in samples}
    out = []
    for key, group in groupby(gaps, key=lambda v: (v["m"], v["fold"])):
        s = lookup[key]
        m = s["m"]
        geo = geometry(m, s["r"])
        signs, valid, lists, _ = geo
        data = list(group)
        d = Counter({x["g"]: x["support"] for x in data})
        x, V, _, H = measure(s, data, geo)
        S = 1 << ((40 * m + 999) // 1000)
        W = Counter(
            {g: V[g] for g in valid if g > threshold(71, m) and d[g] >= x["min_draws"]}
        )
        negative = S * sum(V[g] for g in V if signs[g] < 0)
        missed = S * sum(
            V[g] for g in V if signs[g] > 0 and (g not in lists or not W[g])
        )
        deficit = other = credit = used = 0
        for g, part in lists.items():
            mean = sum(V[h] for h in part)
            used += mean
            delta = S * W[g] - mean
            if g in H:
                assert delta > 0
                deficit += delta
            elif delta > 0:
                other += delta
            else:
                credit -= delta
        assert negative >= used and other * 10000 <= 38 * S * x["off"]
        assert S * x["signed"] == missed + deficit + other - credit - (negative - used)
        out.append(
            {
                "m": m,
                "fold": s["fold"],
                "unit": S,
                "M": x["off"],
                "H": x["H_w"],
                "missed": missed,
                "debit": deficit,
                "other": other,
                "credit": credit,
                "unused": negative - used,
                "net": S * x["signed"],
            }
        )
    return out


if __name__ == "__main__":
    rows = credits(load("sample"), load("gap"))
    save("credits", rows)
    for v in rows:
        if v["m"] >= 52:
            print(
                v["m"],
                v["fold"],
                [
                    round(100 * v[k] / v["M"] / v["unit"], 5)
                    for k in ("missed", "debit", "other", "credit", "unused", "net")
                ],
            )
