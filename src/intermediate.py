"""Reproduce and evaluate the preregistered intermediate-pair census."""

import csv
import subprocess
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from io import StringIO
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FRESH = (29, 30, 32)


def parameters(m):
    floors = [
        next(w for w in range(i + 1) if 3**w >= 2**i) for i in range(1, 2 * m + 1)
    ]
    k = next(w for w in range(2 * m + 1) if 3 ** (5 * w + 7 * m) >= 2 ** (20 * m))

    def radius(a, b):
        x = int(2 ** (m * a / b))
        assert x**b <= 2 ** (a * m) < (x + 1) ** b
        return x

    return " ".join(map(str, (m, k, radius(47, 100), radius(1, 4), *floors))) + "\n"


def census(shells):
    return subprocess.run(
        [ROOT / "build/intermediate_pairs"],
        input="".join(map(parameters, shells)),
        text=True,
        stdout=subprocess.PIPE,
        check=True,
    ).stdout


def threshold(m):
    return int(parameters(m).split()[1])


@cache
def tail(n, k):
    return sum(comb(n, i) for i in range(max(0, k), n + 1))


def mask_weights(m, j):
    left = 2 * m * j // 8
    e = 2 * m * (j + 1) // 8
    outside = left // 2 + m - (e + 1) // 2
    return left, e - left, outside


def reference(m, j):
    """Return conditional agreement counts, via binomial inversion, and the fair counts."""
    left, _, L = mask_weights(m, j)
    p = left // 2
    after = L - p
    r = threshold(m) + left - 2 * m
    moments = []
    for s in range(p + 1):
        common = sum(
            comb(2 * s, t) * tail(left - 2 * s, r - t) ** 2 for t in range(2 * s + 1)
        )
        moments.append(comb(p, s) * common)
    pref = [
        sum((-1) ** (s - a) * comb(s, a) * moments[s] for s in range(a, p + 1))
        for a in range(p + 1)
    ]
    assert min(pref) >= 0 and sum(pref) == tail(left, r) ** 2
    viable = [0] * (L + 1)
    for a, c in enumerate(pref):
        for k in range(after + 1):
            viable[a + k] += c * comb(after, k) * 3 ** (after - k)
    fair = [comb(L, a) * 3 ** (L - a) for a in range(L + 1)]
    assert sum(viable) == 4**after * tail(left, r) ** 2
    return viable, fair


def middle(m, a):
    return 237 * m <= 1000 * a < 800 * m


def central(m, a):
    """Narrower interval from Theorem 6, after the registered experiment."""
    return 256 * m <= 1000 * a < 745 * m


def weight(m, L, a):
    b = (m + 19) // 20
    return F(4**b * comb(a, b), comb(L, b))


def read_hist(raw):
    cells = defaultdict(list)
    for line in csv.DictReader(StringIO(raw)):
        row = {k: int(v) for k, v in line.items()}
        m, j = row["m"], row["block"]
        assert row["A"] == len(cells[m, j])
        cells[m, j].append(row)
    return cells


def evaluate(raw):
    summary = []
    laws = []
    for (m, j), cells in read_hist(raw).items():
        p = cells[0]
        N = p["N"]
        left, bits, L = mask_weights(m, j)
        assert len(cells) == L + 1 and (left, bits, L) == (
            p["left"],
            p["length"],
            p["outside"],
        )
        v, f = reference(m, j)
        obs = [x["far"] for x in cells]
        full = [weight(m, L, a) for a in range(L + 1)]
        w = [z if middle(m, a) else F(0) for a, z in enumerate(full)]

        def avg(c, w):
            return sum(x * y for x, y in zip(c, w)) / sum(c)

        def tv(c, obs=obs):
            return sum(abs(F(x, sum(obs)) - F(y, sum(c))) for x, y in zip(obs, c)) / 2

        p0, pV = avg(f, w), avg(v, w)
        scale = F(2**bits, N**2)
        far = sum(obs) * scale
        mid = avg(obs, w) * far
        cen = sum(z * full[a] for a, z in enumerate(obs) if central(m, a)) * scale
        far_full = avg(obs, full) * far
        all_full = scale * (
            p["viable"] * 4 ** ((m + 19) // 20)
            + sum(x["pairs"] * y for x, y in zip(cells, full))
        )
        top = sum(z * y for a, (z, y) in enumerate(zip(obs, w)) if 2 * a >= m) * scale
        rv = mid / (pV * far)
        r0 = mid / (p0 * far)
        uniform = [F(x, sum(f)) for x in f]
        model = [F(x, sum(v)) for x in v]
        for a, z in enumerate(obs):
            laws.append(
                [
                    m,
                    j,
                    a,
                    f[a],
                    v[a],
                    full[a].numerator,
                    full[a].denominator,
                    int(middle(m, a)),
                    float(F(z, sum(obs))),
                    float(uniform[a]),
                    float(model[a]),
                    float(z * w[a] * scale),
                ]
            )
        summary.append(
            {
                "m": m,
                "block": j,
                "N": N,
                "viable": p["viable"],
                "total": sum(x["pairs"] for x in cells),
                "distant": sum(obs),
                "K_far": far,
                "K_mid": mid,
                "K_half": top,
                "K_weighted_far": far_full,
                "K_all": all_full,
                "p0": p0,
                "pV": pV,
                "R0": r0,
                "RV": rv,
                "TV0": tv(f),
                "TVV": tv(v),
                "K_central": cen,
            }
        )
    return summary, laws


def predictions(summary):
    flags = []
    for m in FRESH:
        rows = [x for x in summary if x["m"] == m]
        assert [x["block"] for x in rows] == list(range(8))
        f, g = rows[0], rows[-1]
        maximum = max(rows, key=lambda x: x["K_mid"])
        fraction = sum(x["K_half"] for x in rows) / sum(x["K_mid"] for x in rows)
        rv = max(abs(x["RV"] - 1) for x in rows)
        variation = max(x["TVV"] for x in rows)
        reduction = abs(g["RV"] - 1) / abs(g["R0"] - 1) if g["R0"] != 1 else None
        tests = [
            maximum["K_mid"] < F(".9") and maximum["block"] <= 4,
            g["R0"] > F("1.04") and abs(f["R0"] - 1) < F(".005"),
            reduction <= F(".1") if reduction is not None else None,
            rv < F(".005") and variation < F(".003"),
            fraction < F(".05"),
        ]
        print(
            "m",
            m,
            "N",
            g["N"],
            "total pairs",
            sum(x["total"] for x in rows),
            "distant",
            sum(x["distant"] for x in rows),
            "predictions",
            tests,
        )
        print(
            "Kmax, j, R0 first and last, RV last, relative error remaining, max RV error, TV, fraction at half"
        )
        print(
            *(
                round(float(x), 10) if x is not None else None
                for x in (
                    maximum["K_mid"],
                    maximum["block"],
                    f["R0"],
                    g["R0"],
                    g["RV"],
                    reduction,
                    rv,
                    variation,
                    fraction,
                )
            )
        )
        flags.append(tests)
    return flags


def exploratory(summary):
    for m in FRESH:
        rows = [x for x in summary if x["m"] == m]
        peak = max(x["K_central"] for x in rows)
        share = sum(x["K_central"] for x in rows) / sum(x["K_mid"] for x in rows)
        print(
            f"Exploratory m={m} max central={float(peak):.9f} share={float(share):.9f}"
        )


def save(summary, laws):
    with open(DATA / "intermediate_blocks.csv", "w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(summary[0].keys())
        for line in summary:
            w.writerow(float(x) if isinstance(x, F) else x for x in line.values())
    with open(DATA / "intermediate_reference.csv", "w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(
            [
                "m",
                "block",
                "A",
                "fair_count",
                "viable_count",
                "weight_num",
                "weight_den",
                "middle",
                "observed_prob",
                "fair_prob",
                "viable_prob",
                "K_piece",
            ]
        )
        w.writerows(laws)


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--reuse", action="store_true", help="Reuse the existing raw counts")
    args = p.parse_args()
    file = DATA / "intermediate_pairs.csv"
    if args.reuse:
        raw = file.read_text()
    else:
        raw = census(FRESH)
        file.write_text(raw)
    summary, laws = evaluate(raw)
    predictions(summary)
    exploratory(summary)
    save(summary, laws)
