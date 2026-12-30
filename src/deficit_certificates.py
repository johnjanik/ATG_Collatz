"""Simultaneous post-registration lower bounds for the population under iid draws.

For Y_g = scaled gap weight / L in a single draw, 0 <= Y_g <= 16.
Testing the entire deterministic family avoids selection on the observed ranks.
Use exact rational lower bounds on the log of each product.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import groupby

from deficit_explore import opportunities
from deficit_sample import load, save
from deficit_tests import geometry, threshold

LOG = 21


def bounds(samples, gaps):
    pool = []
    proof = []
    for m, group in groupby(gaps, key=lambda v: v["m"]):
        batch = [v for v in samples if v["m"] == m]
        L = 1 << (m // 4)
        R = batch[0]["R"]
        n = sum(v["draws"] for v in batch)
        V, V2, D = Counter(), Counter(), Counter()
        for row in group:
            g = row["g"]
            V[g] += F(row["scaled"], L)
            V2[g] += F(row["squared"], L * L)
            D[g] += row["support"]
        _, _, lists, _ = geometry(m, batch[0]["r"])
        J = opportunities(m, batch[0]["r"])
        # Upper bounds for n times the means of O/L^2 and n_w/L.
        off = sum(F(x["off"], L * L) + F(x["off2"], 2 * L**4) for x in batch) + 2 * LOG
        voters = F(3, 2) * sum(F(x["n"], L) for x in batch) + 2 * LOG

        def test(g, part, adjust):
            p = F(2493, 2500) if len(part) > 1 else F(4993, 5000)
            if adjust and not all(J[h] for h in part):
                return False
            coeff = {h: F(J[g], J[h]) if adjust else F(1) for h in part}
            norm = sum(coeff.values())
            t = F(1, 20) * len(part) / norm
            moment = p * V[g] - sum(coeff[h] * V[h] for h in part) / len(part)
            square = (
                p * p * V2[g]
                + norm * sum(coeff[h] * V2[h] for h in part) / len(part) ** 2
            )
            return t * moment - F(5, 2) * t * t * square > LOG

        certified = []
        shifts = Counter()
        corrected = Counter()
        for g, partners in sorted(lists.items()):
            if g <= threshold(71, m) or not V[g]:
                continue
            lower = V[g] - V2[g] / 2 - LOG
            if lower <= off / 1000:
                continue
            freq = F(D[g], n) - F(17, 2000)
            if freq <= 0 or (freq * R) ** 500 <= 1 << (267 * m):
                continue
            if not test(g, partners, False):
                continue
            adj = test(g, partners, True)
            raw = [h - g for h in partners if test(g, [h], False)]
            both = [h - g for h in partners if h - g in raw and test(g, [h], True)]
            certified.append(lower)
            shifts.update(raw)
            corrected.update(both)
            proof.append(
                dict(
                    m=m,
                    g=g,
                    draws=D[g],
                    lower_num=lower.numerator,
                    lower_den=lower.denominator,
                    adjusted=int(adj),
                    edges=" ".join(map(str, raw)),
                    also_adjusted=" ".join(map(str, both)),
                )
            )
        best = max(sorted(shifts), key=shifts.get, default=0)
        low = sum(certified, F(0))
        pool.append(
            dict(
                m=m,
                n=n,
                R=R,
                gaps=len(certified),
                adjusted=sum(v["adjusted"] for v in proof if v["m"] == m),
                n_mass_lower_num=low.numerator,
                n_mass_lower_den=low.denominator,
                off_num=off.numerator,
                off_den=off.denominator,
                voters_num=voters.numerator,
                voters_den=voters.denominator,
                share_ppm=10**6 * low // (L * off),
                U_ppb=10**9 * low // (L * voters),
                best=best,
                best_gaps=shifts[best],
                also_adjusted=corrected[best],
                distinct=len(shifts),
            )
        )
    return pool, proof


if __name__ == "__main__":
    pool, proof = bounds(load("sample"), load("gap"))
    save("bounds", pool)
    save("certificates", proof)
    for row in pool:
        print(row)
