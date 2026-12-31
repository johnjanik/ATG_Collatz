"""Registered comparisons for genuine Collatz rows and two window laws."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import groupby
from math import comb
from pathlib import Path

from post_mark import ratio, write_csv

ROOT = Path("data")


def read(name):
    with (ROOT / f"johnson_{name}.csv").open() as f:
        yield from csv.DictReader(f)


def display(x):
    return ratio(x.numerator, x.denominator)


def inside(m, side, d):
    return (125 if side == "U" else 42) * m < 1000 * d < 464 * m


@lru_cache(None)
def residues(b):
    """Histogram of ordered word pairs by weight, affine constant mod 6, distance."""
    freq = Counter({(0, 0, 0, 0, 0): 1})
    for j in range(b):
        new = Counter()
        for (x, y, c, d, t), v in freq.items():
            for i in range(2):
                for k in range(2):
                    new[
                        x + i,
                        y + k,
                        (3 * c + 2**j) % 6 if i else c,
                        (3 * d + 2**j) % 6 if k else d,
                        t + (i ^ k),
                    ] += v
        freq = new
    return freq


@lru_cache(None)
def window(b, w, rin, rout):
    if rin == -1:
        return tuple(comb(w, j) * comb(b - w, j) for j in range(min(w, b - w) + 1))
    c = (2**b * rout - 3**w * rin) % 6
    h = tuple(residues(b)[w, w, c, c, 2 * j] for j in range(min(w, b - w) + 1))
    assert h[0] and h[0] ** 2 == sum(h)
    return h


def kernel(m, d):
    return 28 ** (m - d) * 22**d


@lru_cache(None)
def law(m, side, x, y):
    total = band = 0
    for i, n in enumerate(x):
        for j, k in enumerate(y):
            v = n * k * kernel(m, 2 * (i + j))
            total += v
            if inside(m, side, 2 * (i + j)):
                band += v
    den = sum(x) * sum(y) * 25**m
    return F(total, den), F(band, den)


def reference(m, side, w1, w2, code):
    a, b, c = (-1, -1, -1) if code == -1 else (code // 36, code // 6 % 6, code % 6)
    return law(m, side, window(m // 2, w1, a, b), window(m // 2, w2, b, c))


def cells():
    def key(r):
        return (
            int(r["m"]),
            r["side"],
            r["group"],
            int(r["w1"]),
            int(r["w2"]),
            int(r["residues"]),
        )

    for label, it in groupby(read("pairs"), key):
        h = {}
        rows = None
        for row in it:
            i, j, n, s = [int(row[k]) for k in ("j1", "j2", "pairs", "separated")]
            assert n >= s >= 0 and n % 2 == s % 2 == 0 and (i, j) not in h
            assert rows in (None, int(row["rows"]))
            rows = int(row["rows"])
            h[i, j] = n, s
        assert rows and sum(p for p, _ in h.values()) == rows * (rows - 1)
        yield label, rows, h


def summarize():
    totals = defaultdict(Counter)
    for (m, side, group, w1, w2, code), rows, h in cells():
        t = totals[m, side, group]
        assert (group == "J") == (code == -1)
        t["cells"] += 1
        t["rows"] += rows
        if rows < 2:
            continue
        n = rows * (rows - 1)
        t["pairs"] += n
        t["nontrivial"] += 1
        a, b = reference(m, side, w1, w2, -1)
        c, d = reference(m, side, w1, w2, code)
        for name, value in zip(
            ["J_mean", "J_band", "local_mean", "local_band"], [a, b, c, d]
        ):
            t[name] += n * value
        for (i, j), (p, s) in h.items():
            assert i <= min(w1, m // 2 - w1) and j <= min(w2, m // 2 - w2)
            d = 2 * (i + j)
            v = kernel(m, d)
            t["sum"] += p * v
            t["equal"] += p * (d == 0)
            if inside(m, side, d):
                t["open"] += p
                t["kept"] += s
                t["band"] += p * v
                t["after"] += s * v
    forecast = [True] * 3
    rows = []
    for (m, side, group), t in sorted(totals.items()):
        n = t["pairs"]
        assert n and t["band"] > 0
        full = F(t["sum"], n * 25**m)
        jerr = full * n / t["J_mean"] - 1
        qerr = full * n / t["local_mean"] - 1
        keep = F(t["after"], t["band"])
        if m >= 24:
            if group == "J":
                forecast[0] &= abs(jerr) < F(".03")
            else:
                forecast[1] &= jerr >= F(".10") and abs(qerr) <= abs(jerr) / 2
                if m >= 26:
                    forecast[2] &= keep > F(".90")
        rows.append(
            dict(
                m=m,
                side=side,
                group=group,
                **{
                    k: t[k]
                    for k in (
                        "cells",
                        "nontrivial",
                        "rows",
                        "pairs",
                        "equal",
                        "open",
                        "kept",
                    )
                },
                full=display(full),
                **{k: display(t[k] / n) for k in ("J_mean", "local_mean")},
                error_J=display(jerr),
                error_local=display(qerr),
                band=display(F(t["band"], n * 25**m)),
                after=display(F(t["after"], n * 25**m)),
                **{k: display(t[k] / n) for k in ("J_band", "local_band")},
                retained=display(keep),
            )
        )
        print(
            m, side, group, n, *(round(float(z), 6) for z in (full, jerr, qerr, keep))
        )
    print("Forecasts 3 to 5", forecast)
    return rows, forecast


if __name__ == "__main__":
    write_csv(ROOT / "johnson_means.csv", summarize()[0])
