"""Reproduce the parity-imbalance study registered at d954dee."""

import argparse
import csv
import hashlib
import subprocess
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory

import intermediate

BASE = intermediate.ROOT
BUILD = BASE / "build"
SHELLS = tuple(range(26, 43, 2))
LONG = (32, 34, 36, 38, 40)
HEADERS = {
    "shells": "m N B sumY sumZ",
    "words": "m block word n high",
    "levels": "m block length reverse level nodes positive above odd_above loo singleton peak parent_sq detail",
    "joint": "m block length mode forward reverse n high",
    "adaptive": "m block length erase greedy both n high",
    "common": "m block length eligible shared shared_high",
}


def parameters(m):
    v = intermediate.parameters(m).split()
    return " ".join(v[:2] + v[4:]) + "\n"


def run(m, prefix, force=False):
    raw = prefix.with_suffix(".bin")
    with raw.open("wb") as f:
        subprocess.run(
            [BUILD / "parity_split_scan", *(["--windows"] if force else [])],
            input=parameters(m),
            text=True,
            stdout=f,
            check=True,
        )
    if m in SHELLS and not force:
        expected = dict(
            line.split()[::-1]
            for line in (BASE / "data/parity_splits_streams.sha256")
            .read_text()
            .splitlines()
        )
        digest = hashlib.sha256()
        with raw.open("rb") as f:
            for chunk in iter(lambda: f.read(2**20), b""):
                digest.update(chunk)
        if digest.hexdigest() != expected[f"split-{m}.bin"]:
            raise ValueError(f"Shell {m} changed before compression")
    with prefix.with_name(prefix.name + "-run.csv").open("w") as out:
        subprocess.run(
            [BUILD / "parity_split_count", raw, prefix], stdout=out, check=True
        )


def readout(prefix):
    def lines(name):
        with prefix.with_name(prefix.name + "-" + name + ".csv").open() as f:
            return list(csv.reader(f))

    def records(k, vs):
        return [dict(zip(HEADERS[k].split(), map(int, row), strict=True)) for row in vs]

    v = lines("run")
    result = {k: records(k, lines(k)) for k in ("words", "levels", "joint", "adaptive")}
    result.update(shells=records("shells", v[:1]), common=records("common", v[1:]))
    return result


def path(k):
    return BASE / "data" / f"parity_splits_{k}.csv"


def load(k):
    with path(k).open() as f:
        return [{z: int(x) for z, x in row.items()} for row in csv.DictReader(f)]


def save(k, values):
    with path(k).open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(values[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(values)


def grouped(table):
    c = {}
    for z in table:
        c.setdefault((z["m"], z["block"]), []).append(z)
    return c


def summarize(d):
    joint = grouped(d["joint"])
    adaptive = grouped(d["adaptive"])
    shells = {v["m"]: v for v in d["shells"]}
    counts = []
    for v in d["common"]:
        m, j, l = v["m"], v["block"], v["length"]
        k = (l + 24) // 25
        s = shells[m]
        assert v["eligible"] <= s["N"]
        base = dict(**v, N=s["N"], B=s["B"], read=(24 * l + 24) // 25, required=k)
        for mode, name in enumerate(("full", "early", "loo")):
            r = [x for x in joint[m, j] if x["mode"] == mode]
            for col, tot in (("n", v["eligible"]), ("high", s["B"])):
                assert sum(x[col] for x in r) == tot
                for side in ("forward", "reverse", "both"):
                    val = sum(
                        x[col]
                        for x in r
                        if (
                            min(x["forward"], x["reverse"])
                            if side == "both"
                            else x[side]
                        )
                        >= k
                    )
                    base[name + "_" + side + ("_high" if col == "high" else "")] = val
        for erase in (0, 1, 8):
            rows = [x for x in adaptive[m, j] if x["erase"] == erase]
            for col, tot in (("n", v["eligible"]), ("high", s["B"])):
                assert sum(x[col] for x in rows) == tot
                items = {
                    "both": sum(x[col] for x in rows if x["both"]),
                    "greedy": sum(x[col] for x in rows if x["greedy"] >= k),
                    "three": sum(
                        x[col] for x in rows if x["greedy"] >= k and x["both"]
                    ),
                }
                for key, value in items.items():
                    idx = f"cut{erase}_{key}" + ("_high" if col == "high" else "")
                    if not erase and key == "both":
                        assert (
                            base["full_both" + ("_high" if col == "high" else "")]
                            == value
                        )
                    else:
                        base[idx] = value
        counts.append(base)
    return counts


def evaluate(table):
    total = {
        m: sum(x["full_both"] for x in table if x["m"] == m and x["block"] < 8)
        for m in SHELLS
    }
    print("Eight-block joint incidences", total)
    a = {(x["m"], x["block"]): x for x in table}
    print(
        "m window N_eligible frequency high_frequency early loo/full joint/product greedy_joint erase8_joint"
    )
    for m in LONG:
        for j in (8, 9):
            x = a[m, j]
            b = x["full_both"]
            p = x["full_forward"] * x["full_reverse"]
            print(
                m,
                j,
                x["eligible"],
                round(b / x["eligible"], 7),
                round(x["full_both_high"] / x["B"], 7),
                x["early_both"],
                round(x["loo_both"] / b, 6) if b else None,
                round(x["eligible"] * b / p, 7) if p else None,
                x["cut0_three"],
                x["cut8_three"],
            )
    x, y = a[40, 8], a[40, 9]
    z = a[32, 8]
    tests = [
        all(total[m] == 0 for m in SHELLS if m >= 32) and max(total[26], total[28]) > 0
    ]
    tests.append(
        all(
            100 * v["full_both"] > v["eligible"] and 100 * v["full_both_high"] > v["B"]
            for m in (32, 36, 40)
            for v in (a[m, 8], a[m, 9])
        )
    )
    tests.append(
        all(20 * v["early_both"] < v["full_both"] for v in (x, y))
        if min(x["full_both"], y["full_both"])
        else None
    )
    tests.append(
        5 * z["loo_both"] < 3 * z["full_both"]
        and 5 * x["loo_both"] > 3 * x["full_both"]
        if min(x["full_both"], z["full_both"])
        else None
    )
    products = [v["full_forward"] * v["full_reverse"] for v in (x, y)]
    tests.append(
        F(y["full_both"], y["eligible"]) > F(x["full_both"], x["eligible"])
        and any(
            20 * abs(v["eligible"] * v["full_both"] - p) >= p
            for v, p in zip((x, y), products)
        )
        if all(products)
        else None
    )
    print("Registered outcomes", tests)
    return tests


def generate(reuse=False, raw=False):
    if reuse:
        d = {k: load(k) for k in HEADERS}
    else:
        d = {k: [] for k in HEADERS}
        for m in SHELLS:
            with TemporaryDirectory(dir=BUILD) as td:
                prefix = (BUILD if raw else Path(td)) / f"reader-{m}"
                if not raw:
                    run(m, prefix)
                block = readout(prefix)
                for k in HEADERS:
                    d[k].extend(block[k])
        for k in HEADERS:
            save(k, d[k])
    summary = summarize(d)
    save("summary", summary)
    evaluate(summary)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    how = p.add_mutually_exclusive_group()
    how.add_argument(
        "--reuse",
        action="store_true",
        help="Use committed counts to rebuild the summary",
    )
    how.add_argument(
        "--raw", action="store_true", help="Use existing reader CSV files in build"
    )
    args = p.parse_args()
    generate(args.reuse, args.raw)
