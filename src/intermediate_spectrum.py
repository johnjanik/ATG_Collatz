"""Exploratory Walsh computation of the untrimmed energy and the fair residual."""

import argparse
import csv
import subprocess
from collections import defaultdict
from fractions import Fraction as Q
from io import StringIO
from math import comb

from intermediate import DATA, FRESH, ROOT, mask_weights, parameters, tail, threshold

SPECTRUM = (*FRESH, 36, 38, 40)


def census(shells, local_file=None):
    chunks = []
    for m in shells:
        args = parameters(m).split()
        chunks.append(" ".join(args[:2] + args[4:]) + "\n")
    args = [ROOT / "build/intermediate_spectrum"]
    if local_file is not None:
        args.append(local_file)
    return subprocess.run(
        args,
        input="".join(chunks),
        text=True,
        stdout=subprocess.PIPE,
        check=True,
    ).stdout


def coefficient(m, j, post, u):
    if post:
        return Q(0)
    left, _, _ = mask_weights(m, j)
    r = threshold(m) - 2 * m + left
    return Q(
        sum((-1) ** h * comb(u, h) * tail(left - u, r - h) for h in range(u + 1)),
        2**left,
    )


def summary(raw):
    by_block = defaultdict(lambda: [[0] * 3 for _ in range(3)])
    sizes = {}
    for row in csv.DictReader(StringIO(raw)):
        m, j, n, _big, s, p, u, k, S, T = map(int, row.values())
        sizes[m, j] = n
        _a, q, L = mask_weights(m, j)
        b = (m + 19) // 20
        assert b == 2
        f = Q(comb(L - s, b - s), comb(L, b))
        h = coefficient(m, j, p, u)
        energy = Q((1 << q) * T, n**2)
        model = k * h * h / (1 << q)
        distance = energy + model - 2 * h * S / n
        assert distance >= 0
        by_block[m, j][s][0] += f * energy
        by_block[m, j][s][1] += f * model
        by_block[m, j][s][2] += f * distance
    out = []
    for (m, j), values in by_block.items():
        n = sizes[m, j]
        _a, q, L = mask_weights(m, j)
        b = (m + 19) // 20
        P = coefficient(m, j, 0, 0)
        energy, model, dist = map(sum, zip(*values))
        independent = (2**q * 4**b * P - model) / n
        out.append(
            {
                "m": m,
                "block": j,
                "K_all": energy,
                "fair": model,
                "discrepancy": dist,
                "independent": independent,
                "dispersion": dist / independent,
                "D0": values[0][2],
                "D1": values[1][2],
                "D2": values[2][2],
            }
        )
    return out


def save(raw):
    rows = summary(raw)
    assert tuple((r["m"], r["block"]) for r in rows) == tuple(
        (m, j) for m in SPECTRUM for j in range(8)
    )
    with open(DATA / "intermediate_energy.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(rows[0].keys())
        for r in rows:
            w.writerow(float(x) if isinstance(x, Q) else x for x in r.values())
    for m in SPECTRUM:
        eligible = [r for r in rows if r["m"] == m]
        print(
            m,
            *(
                f"{float(max(x[k] for x in eligible)):.10g}"
                for k in ("K_all", "discrepancy", "dispersion")
            ),
            "last",
            *(
                f"{float(eligible[-1][k]):.10g}"
                for k in ("K_all", "fair", "discrepancy", "dispersion")
            ),
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--reuse", action="store_true")
    ap.add_argument("--input", type=str)
    args = ap.parse_args()
    file = DATA / "intermediate_spectrum.csv"
    if args.reuse:
        raw = file.read_text()
    elif args.input:
        with open(args.input) as src:
            raw = src.read()
    else:
        raw = census(SPECTRUM, ROOT / "build/intermediate-local.raw")
    save(raw)
    if not args.reuse:
        file.write_text(raw)
