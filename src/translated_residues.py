"""Exploratory translation constraints preserving residues or both gap valuations."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import groupby

import translated_gaps as tg
from translated_rank import band, candidates


def signature(g):
    i = j = 0
    while g % 2 == 0:
        g //= 2
        i += 1
    while g % 3 == 0:
        g //= 3
        j += 1
    return i, j, g % 6


def compute():
    output = []
    for m, group in groupby(tg.raw_data(), key=lambda z: z[0]):
        width = 1 << ((4 * m + 999) // 1000)
        modulus = 6 ** ((m + 99) // 100)
        projection = absolute = Fraction(0)
        off = val_flow = mod_flow = covered = linked = matched = 0
        L = 1 << (m - 3 * m // 4)
        S = band(m)[1]
        sig = {g: signature(g) for g in range(1, L)}
        for key, rows in groupby(group, key=lambda z: z[:3]):
            _, b, _r = key
            q = 1 << (b + 1 - 3 * m // 4)
            weight = {g: v for _, _, _, g, n, s, v, h in rows if g}
            off += sum(weight.values())
            profiles = defaultdict(Counter)
            by_congruence = defaultdict(lambda: [[], []])
            by_val = defaultdict(lambda: [[], []])
            ranks = defaultdict(lambda: [[], []])
            for lists in candidates(*key):
                for j, data in enumerate(lists):
                    for u, g in data:
                        v = weight.get(g, 0)
                        profiles[sig[g]][j] += 1
                        profiles[sig[g]]["mass"] += v
                        if v:
                            by_congruence[g % modulus][j].append((u, v))
                            by_val[sig[g]][j].append((u, v))
                        ranks[g // (L // width), g % modulus][j].append((u, g))
            assert sum(x["mass"] for x in profiles.values()) == sum(weight.values())
            for f in profiles.values():
                pred = Fraction(f["mass"] * (f[0] - f[1]), f[0] + f[1])
                projection += pred
                absolute += abs(pred)
            # Preserve the signed offsets of absolute gaps. Their negatives
            # are compared by reflecting the same edges.
            for a, bins in by_congruence.values():
                mod_flow += tg.transport(sorted(a), sorted(bins), q // 16)
            for a, bins in by_val.values():
                val_flow += tg.transport(sorted(a), sorted(bins), q // 16)
            for a, bins in ranks.values():
                bins.sort()
                for i, (u, g) in enumerate(sorted(a)):
                    for u2, g2 in bins[i : i + S]:
                        if abs(u - u2) > q // 16:
                            continue
                        assert (g2 - g) % modulus == 0
                        x, y = weight.get(g, 0), weight.get(g2, 0)
                        covered += x + y
                        if x and y:
                            linked += x + y
                        matched += 2 * min(x, y)
        assert matched <= linked <= covered <= S * off and matched <= S * mod_flow
        output.append(
            {
                "m": m,
                "P": width,
                "S": S,
                "modulus": modulus,
                "off": off,
                "covered": covered,
                "populated": linked,
                "matched": matched,
                "mod_flow": mod_flow,
                "val_flow": val_flow,
                "projected_num": projection.numerator,
                "projected_den": projection.denominator,
                "absolute_num": absolute.numerator,
                "absolute_den": absolute.denominator,
            }
        )
    return output


if __name__ == "__main__":
    data = compute()
    tg.save("residues", data)
    for d in data:
        print(
            d["m"],
            *(
                round(d[k] / d["off"] / d["S"], 8)
                for k in ("covered", "populated", "matched")
            ),
            *(round(d[k] / d["off"], 8) for k in ("mod_flow", "val_flow")),
            *(
                round(d[k + "_num"] / d[k + "_den"] / d["off"], 8)
                for k in ("projected", "absolute")
            ),
        )
