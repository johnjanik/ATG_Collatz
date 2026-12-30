"""Exploratory first four positions, including the larger shells at 40 and 42."""

import argparse
import csv
from itertools import groupby
from pathlib import Path

import translated_gaps as tg

EXTRA = (40, 42)


def ingest(file):
    shells = []
    gaps = []
    for line in file.read_text().splitlines():
        if line.startswith("shell,"):
            shells.append(
                dict(zip(tg.SHELL, map(int, line.split(",")[1:]), strict=True))
            )
        else:
            gaps.append(
                dict(
                    zip(
                        tg.HEADER.strip().split(","),
                        map(int, line.split(",")),
                        strict=True,
                    )
                )
            )
    assert tuple(x["m"] for x in shells) == EXTRA
    tg.save("extra_shells", shells)
    tg.save("extra_raw", gaps)


def records():
    for x in tg.raw_data():
        if x[1] < 2 * x[0] + 4:
            yield x
    with tg.path("extra_raw").open() as f:
        assert next(f) == tg.HEADER
        yield from (tuple(map(int, line)) for line in csv.reader(f))


def tables():
    peaks = {}
    levels = []
    by_time = {}
    for key, part in groupby(records(), key=lambda x: x[:3]):
        m, b, r = key
        rows = list(part)
        result = tg.analyze(key, rows)
        levels.append(result)
        by_time[m, b] = by_time.get((m, b), 0) + result["rows"]
        cut = tg.threshold(71, m)
        for _, _, _, g, n, s, v, d in rows:
            if g > cut and d > peaks.get(m, (0,))[0]:
                peaks[m] = (d, b, r, g)
    totals = tg.aggregate(levels, False)
    shell = tg.load("shells") + tg.load("extra_shells")
    old = {x["m"]: x for x in tg.prev.old.load("shells")}
    for row, stat in zip(totals, shell, strict=True):
        m = stat["m"]
        assert row["m"] == m
        if m in EXTRA:
            assert all(stat[k] == v for k, v in old[m].items())
        assert all(by_time[m, 2 * m + i] == stat["good"] for i in range(4))
        assert row["rows"] == 4 * stat["good"]
        row["support_cut"] = tg.threshold(534, m)
        row.update(dict(zip(["peak", "b", "r", "g"], peaks[m], strict=True)))
    return totals


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--from-file", type=Path)
    mode.add_argument("--reuse", action="store_true")
    opt = parser.parse_args()
    if not opt.reuse:
        file = opt.from_file or tg.ROOT / "build/translated-extra.csv"
        if not opt.from_file:
            tg.run(EXTRA, file)
        ingest(file)
    data = tables()
    tg.save("early", data)
    for d in data:
        print(
            d["m"],
            d["peak"],
            d["support_cut"],
            d["kept_count"],
            d["retained"],
            d["surplus"],
            d["deficit"],
            *(
                round(d[k] / d["off"], 8)
                for k in ("first_overlap", "allowed", "free", "retained")
            ),
        )
