"""Tabulate the preregistered tests, then explore the last missing trit."""

import argparse
import csv
import random
import subprocess
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path

from entrance_shells import write
from joint_selections import DATA, ROOT, inputs

DEPTHS = DATA / "entrance_depths.csv"
ROWS = ROOT / "build/entrance-rows.csv"
SHELLS = range(12, 24)
POOL = range(18, 24)
TRIALS = 10000
SEED = 6309297


def read(path):
    with path.open() as f:
        for row in csv.DictReader(f):
            yield {k: int(v) for k, v in row.items()}


def depths():
    D = defaultdict(dict)
    for row in read(DEPTHS):
        D[row["m"], row["v"]][row["h"]] = row
    return D


def forecast(c, g):
    if c["entrances"] < 4:
        return F()
    return F(comb(g["entrances"], 4) * c["tickets"], comb(c["entrances"], 4))


def totals(cells, base=lambda u: 0):
    # Calibrate separately by shell and total past weight, then sum.
    n = g = tickets = observed = hist = full = 0
    predicted = F()
    for cell in cells:
        u = cell[0]["u"]
        A, G = cell[base(u)], cell[u + 1]
        n += A["entrances"]
        g += G["entrances"]
        tickets += A["tickets"]
        observed += G["tickets"]
        hist += A["histogram"]
        full += A["full"]
        predicted += forecast(A, G)
    return n, g, tickets, hist, full, observed, predicted


def reports():
    D = depths()
    by_shell = []
    for m in [*SHELLS, 0]:
        cells = [c for (i, _), c in D.items() if i == m or (m == 0 and i in POOL)]
        n, g, r, i, f, s, a = totals(cells)
        c, _, j, _, _, _, b = totals(cells, lambda u: u // 2)
        by_shell.append(
            [m, n, c, g, r, j, i, f, s, f"{float(a):.12g}", f"{float(b):.12g}"]
        )
    write(
        DATA / "entrance_forecasts.csv",
        "m ambient halfway genuine ambient_R halfway_R histogram full genuine_R prediction half_prediction",
        by_shell,
    )
    print("Pool, m=18..23", by_shell[-1])
    print("R(G)/R(A), ratios to A and C forecasts", s / r, float(s / a), float(s / b))
    assert 10**6 * s < r and a / 2 <= s <= 2 * a and s <= b <= a
    last = []
    for k in range(17):
        n, g, r, i, f, s, a = totals(cells, lambda u, k=k: u - k)
        last.append([k, n, r, i, f, s, f"{float(a):.12g}"])
    write(
        DATA / "entrance_remaining.csv",
        "missing entrances tickets histogram full observed predicted",
        last,
    )


def ticket(x, y):
    return (x[1] ^ y[1]) | (x[2] ^ y[2])


def sides(rows):
    seen = defaultdict(list)
    edges = []
    for x in rows:
        for y in seen[x[3]]:
            edges.append((x, y, ticket(x, y)))
        seen[x[3]].append(x)
    return edges


def quads(rows, m):
    # Rows are (terminal, first bits, second bits, suffix address, X, trit mask).
    for (x, y, p), (z, w, q) in combinations(sides(rows), 2):
        if x[0] in (z[0], w[0]) or y[0] in (z[0], w[0]):
            continue
        b = comb(m - (p | q | ticket(x, z)).bit_count(), (m + 19) // 20)
        if b:
            yield x, y, z, w, 8 * b


def simulate(candidates, g, m, rng):
    totals = []
    for _ in range(TRIALS):
        draw = rng.sample(candidates, g)
        totals.append(sum(r[-1] for r in quads(draw, m)))
    return totals


def exploratory(path):
    D = depths()
    rng = random.Random(SEED)
    sim = {name: [0] * TRIALS for name in ["ambient", "half"]}
    cells = defaultdict(list)
    for row in read(path):
        m, v, x, z, a, b, rank, bits = row.values()
        if m in POOL:
            cells[m, v].append(((z, a, b, x % (1 << (69 * m // 100)), x, bits), rank))
    trits, records, profile, live = Counter(), [], [], []
    for (m, v), lst in sorted(cells.items()):
        C = D[m, v]
        u = C[0]["u"]
        g = C[u + 1]["entrances"]
        for name, h in [("ambient", 0), ("half", u // 2)]:
            sample = [r for r, rank in lst if rank >= h]
            assert len(sample) == C[h]["entrances"]
            sim[name] = [a + b for a, b in zip(sim[name], simulate(sample, g, m, rng))]
        last = [r for r, rank in lst if rank >= u - 1]
        assert len(last) == C[u - 1]["entrances"]
        profile.append([m, v, *(sum(r[-1] == i for r in last) for i in range(1, 8))])
        for z, a, b, res, x, mask in last:
            records.append([m, v, x, z, a, b, mask])
        for x, y, z, w, weight in quads(last, m):
            masks = [r[-1] for r in (x, y, z, w)]
            for phases in product(
                *[[i for i in range(3) if mask & (1 << i)] for mask in masks]
            ):
                # Expand all eight orientations explicitly.
                for l, r in [(phases[:2], phases[2:]), (phases[2:], phases[:2])]:
                    for f, g2 in product([l, l[::-1]], [r, r[::-1]]):
                        trits[f + g2] += weight // 8
            if all(mask & 1 for mask in masks):
                live.append([m, v, weight, *(r[4] for r in (x, y, z, w))])
    write(DATA / "entrance_last.csv", "m v x z first second trits", records)
    write(
        DATA / "entrance_trits.csv",
        "m v only0 only1 either01 only2 either02 either12 all",
        profile,
    )
    write(
        DATA / "entrance_phases.csv",
        "a b c d tickets",
        [(*r, trits[r]) for r in product(range(3), repeat=4)],
    )
    write(DATA / "entrance_live.csv", "m v tickets x1 x2 x3 x4", live)
    print(
        "Before shell check, all-zero trit and all trit assignments",
        trits[(0,) * 4],
        sum(trits.values()),
    )
    out = []
    for name, draws in sim.items():
        draws.sort()
        out.extend((name, n, c) for n, c in sorted(Counter(draws).items()))
        print(
            name,
            "mean, 2.5%, 50%, 97.5%, <=224",
            sum(draws) / TRIALS,
            *(draws[i] for i in (249, 4999, 9749)),
            sum(x <= 224 for x in draws),
        )
    write(DATA / "entrance_simulation.csv", "population tickets trials", out)


def higher_weights():
    # Exploratory extension, excluding the original minimum u. Compare
    # u*log2(3)-t <= 0.293m without a floating-point boundary.
    for m in range(12, 19):
        t = 2 * m - 69 * m // 100
        for u in range(1, t + 1):
            if 3 ** (u - 1) >= 2**t and 3 ** (1000 * u) <= 2 ** (1000 * t + 293 * m):
                yield m, u


def higher():
    lines = [f"{inputs([m]).strip()} {u}\n" for m, u in higher_weights()]
    records = ROOT / "build/entrance-higher-raw.csv"
    with (DATA / "entrance_higher.csv").open("w") as f:
        subprocess.run(
            [ROOT / "build/entrance_pasts", "--higher", records],
            input="".join(lines),
            text=True,
            check=True,
            stdout=f,
        )
    header, *rows = records.read_text().splitlines()
    (DATA / "entrance_higher_witnesses.csv").write_text(
        "\n".join([header, *sorted(rows)]) + "\n"
    )
    print("Higher weights, unordered pairs of sides", len(rows), flush=True)


def produce():
    with DEPTHS.open("w") as f:
        subprocess.run(
            [ROOT / "build/entrance_pasts", ROWS],
            input=inputs(SHELLS),
            text=True,
            check=True,
            stdout=f,
        )
    with (DATA / "entrance_mergers.csv").open("w") as f:
        subprocess.run([ROOT / "build/entrance_mergers"], stdout=f, check=True)
    higher()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--reuse", type=Path, help="tabulate from existing depths and archived rows"
    )
    args = cli.parse_args()
    if not args.reuse:
        produce()
    reports()
    exploratory(args.reuse or ROWS)
