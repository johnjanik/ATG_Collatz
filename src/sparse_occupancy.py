"""Census driver and exact decisions for the sparse occupancy study."""

import csv
import subprocess
import sys
from math import comb
from pathlib import Path

ROOT = Path("build/sparse-occupancy")
LENGTHS = (24, 28, 32, 36)
COMP = ("all", "gap", "unit")
FIELDS = (
    "m",
    "prefixes",
    "N",
    "B",
    "sparse",
    "sparse_high",
    "sparse_band",
    "sparse_band_high",
    "sumY",
    "sumZ",
)


def ceil_weight(time, den=1, offset=0):
    return next(
        i for i in range(time + 1) if 3 ** (den * i) << offset >= 1 << (time * den)
    )


def cuts(m):
    L = 2 ** (m - 3 * m // 4)
    k = next(i for i in range(2 * m + 1) if 3 ** (5 * i + 7 * m) >= 1 << (20 * m))
    end = (3781051 * m + 1584962 - 1) // 1584962
    assert (
        2**1584962 < 3**1000000 < 2**1584963
        and (end - 1) * 1584963 < 3781051 * m <= end * 1584962
    )
    vmin = next(i for i in range(1, L + 1) if i**40 >= 1 << (3 * m))
    args = [m, k, end, vmin]
    args.extend(ceil_weight(i) for i in range(1, 2 * m + 1))
    args.extend(ceil_weight(i, 50, 37 * m) for i in range(1, 4 * m + 1))
    a = b = 1
    for i in range(1, L + 1):
        while a**1000 < i**989:
            a += 1
        while (b + 1) ** 100 <= i**101:
            b += 1
        args.extend((a, b))
    return args


def census(m, output):
    args = cuts(m)
    raw = subprocess.run(
        [ROOT / "scan"],
        input=" ".join(map(str, args)),
        text=True,
        capture_output=True,
        check=True,
    ).stdout
    print(raw, flush=True)
    output.write_text(raw)


def parse(raw):
    lines = [list(map(int, row.split())) for row in raw.splitlines()]
    pop = dict(zip(FIELDS, lines[0], strict=True))
    cells = {(h, c): (a, b, z) for h, c, a, b, z in lines[1:]}
    assert len(cells) == 6
    return pop, cells


def summarize(records):
    pops = []
    pairs = []
    for m in LENGTHS:
        pop, cells = records[m]
        n = 2 * m
        cut = cuts(m)[1]
        fair = sum(comb(n, i) for i in range(cut, n + 1))
        pop = dict(pop, k=cut, bin_num=fair, bin_den=2**n)
        pops.append(pop)
        for part in ("all", "high"):
            for k, comp in enumerate(COMP):
                vals = cells[1, k]
                if part == "all":
                    vals = tuple(x + y for x, y in zip(vals, cells[0, k], strict=True))
                count, hits, num = vals
                den = (n // 4) ** 8
                pairs.append(
                    {
                        "m": m,
                        "part": part,
                        "cut": comp,
                        "pairs": count,
                        "hits": hits,
                        "weight_num": num,
                        "weight_den": den,
                        "expected_weight": f"{num / den:.7f}",
                        "expected_fair": f"{count / 16:.4f}",
                    }
                )
    return pops, pairs


def forecast(pops, pairs):
    d = {p["m"]: p for p in pops}
    idx = {(p["m"], p["cut"]): p for p in pairs if p["part"] == "high"}
    u = idx[36, "unit"]

    def together(vals):
        return False if False in vals else None if None in vals else True

    rates = []
    matches = []
    for m in (32, 36):
        p = d[m]
        a = p["sparse_high"] * p["bin_den"]
        b = p["sparse"] * p["bin_num"]
        rates.append(10 * abs(a - b) < b if b else None)
        row = idx[m, "unit"]
        z = row["weight_num"]
        matches.append(
            20 * abs(row["hits"] * row["weight_den"] - z) < 3 * z if z else None
        )
    total = idx[36, "all"]["hits"]
    wide = idx[36, "gap"]["hits"]
    tests = [
        2 * d[36]["sparse"] > d[36]["N"],
        together(rates),
        total <= 10 * u["hits"] <= 8 * total if total else None,
        2 * u["hits"] < wide if wide else None,
        together(matches),
        320 * u["hits"] > 23 * u["pairs"] if u["pairs"] else None,
    ]
    return [
        {"id": j, "result": {True: "pass", False: "fail", None: "inconclusive"}[x]}
        for j, x in enumerate(tests, 1)
    ]


def save(name, table):
    with (ROOT / (name + ".csv")).open("w", newline="") as f:
        wr = csv.DictWriter(f, list(table[0]), lineterminator="\n")
        wr.writeheader()
        wr.writerows(table)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1] == "scan":
        for m in map(int, sys.argv[2:]):
            census(m, ROOT / f"{m}.txt")
    elif sys.argv[1] == "tables":
        pops, pairs = summarize(
            {m: parse((ROOT / f"{m}.txt").read_text()) for m in LENGTHS}
        )
        checks = forecast(pops, pairs)
        for name, t in [("populations", pops), ("pairs", pairs), ("forecasts", checks)]:
            save(name, t)
            for row in t:
                print(*row.values())
    else:
        raise ValueError("Use scan or tables")
