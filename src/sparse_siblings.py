"""Complete sparse-prefix census, registered at be5bd8a."""

import argparse
import csv
import subprocess
from fractions import Fraction as F
from io import StringIO

import parity_splits as old

ROOT = old.BASE
SHELLS = (24, 28, 32, 36, 38)
COLUMNS = {
    "gaps": "m end weight g count same scaled",
    "floor": "m good good_high",
    "folded": "m block reverse d votes cells L pairs positive2",
    "quarters": "m block quarter d votes cells L pairs positive2",
    "shells": "m t N B sumY sumZ",
    "prefixes": "m weight size prefixes high",
    "sizes": "m z cells odd L positive marked strong",
    "words": "m block word n high sparse sparse_high",
    "parents": "m block reverse d c votes odd cells L positive pairs marked large large_marked peak",
}


def parse(lines):
    out = {k: [] for k in COLUMNS}
    for k, *v in csv.reader(lines):
        out[k].append(dict(zip(COLUMNS[k].split(), map(int, v), strict=True)))
    return out


def parameters(m):
    # Exact integer comparisons for the two height floors.
    powers = [3 ** (100 * w) for w in range(4 * m + 1)]

    def bound(i, drop):
        return next(
            w for w, power in enumerate(powers) if power >= 1 << (100 * i - drop * m)
        )

    return (
        old.parameters(m).strip()
        + " "
        + " ".join(
            map(
                str,
                [
                    *(bound(i, 74) for i in range(2 * m + 1, 4 * m + 1)),
                    bound(4 * m, 49),
                ],
            )
        )
        + "\n"
    )


def run(ms):
    res = subprocess.run(
        [ROOT / "build/sparse_siblings"],
        input="".join(parameters(m) for m in ms),
        text=True,
        capture_output=True,
        check=True,
    )
    print(res.stderr.strip())
    return parse(StringIO(res.stdout))


def path(key):
    return ROOT / "data" / f"sparse_siblings_{key}.csv"


def save(key, rows):
    with path(key).open("w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load(key):
    with path(key).open() as f:
        return [{k: int(v) for k, v in row.items()} for row in csv.DictReader(f)]


def metrics(rows):
    a = {
        k: sum(x[k] for x in rows)
        for k in (
            "votes",
            "cells",
            "L",
            "pairs",
            "positive",
            "marked",
            "large",
            "large_marked",
        )
    }
    g = sum((2 * x["odd"] - x["votes"]) ** 2 for x in rows)
    return dict(**a, G=g, cross=g - a["L"])


def summarize(data):
    summary = []
    blocks = []
    for s in data["shells"]:
        m = s["m"]
        v = [x for x in data["parents"] if x["m"] == m]
        f = [
            x for x in data["prefixes"] if x["m"] == m and x["size"] < 1 << (m - s["t"])
        ]
        pops = sum(x["prefixes"] * x["size"] for x in f)
        h = sum(F(x["L"], x["z"]) for x in data["sizes"] if x["m"] == m)
        summary.append(
            dict(
                **s,
                sparse=pops,
                sparse_high=sum(x["high"] for x in f),
                **metrics(v),
                H_num=h.numerator,
                H_den=h.denominator,
            )
        )
        for j in range(8):
            part = [r for r in v if r["block"] == j]
            blocks.append(dict(m=m, block=j, **metrics(part)))
    return summary, blocks


def evaluate(summary, blocks):
    def ratio(a, b):
        return F(a, b) if b else None

    def whole(seq):
        vals = list(seq)
        return None if None in vals else all(vals)

    def test(x, pred):
        return None if x is None else pred(x)

    def window(m, j):
        x = next(z for z in blocks if z["m"] == m and z["block"] == j)
        return ratio(x["L"], x["votes"])

    tests = {i: [] for i in range(1, 6)}
    excess = []
    print("m sparse L/V H/P last/first cross/L local_mark mark16+ L/pairs")
    for x in summary:
        m = x["m"]
        a = ratio(x["sparse"], x["N"])
        b = ratio(x["L"], x["votes"])
        c = ratio(x["H_num"], x["H_den"] * x["cells"])
        d = ratio(window(m, 7), window(m, 0)) if window(m, 7) is not None else None
        e = ratio(x["cross"], x["L"])
        f = ratio(x["marked"], x["votes"])
        g = ratio(x["large_marked"], x["large"])
        print(
            m,
            *(
                f"{float(y):.8f}" if y is not None else "-"
                for y in (a, b, c, d, e, f, g, ratio(x["L"], x["pairs"]))
            ),
        )
        if m >= 32:
            tests[1].append(test(a, lambda y: y > F(".95")))
            tests[2].extend(test(y, lambda z: F(".9") < z < F("1.1")) for y in (b, c))
        if m >= 36:
            tests[3].append(test(d, lambda y: y > 1))
            excess.append(test(d, lambda y: y >= F("1.01")))
            tests[4].append(test(e, lambda y: abs(y) < F(".2")))
            tests[5].append(None if f is None or g is None else f > F(".15") and g < f)
    tests[3].append(None if None in excess else any(excess))
    result = [whole(v) for v in tests.values()]
    print("Predictions", result)
    return result


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    modes = arg.add_mutually_exclusive_group()
    modes.add_argument("--reuse", action="store_true")
    modes.add_argument("--from-file", type=argparse.FileType("r"))
    opt = arg.parse_args()
    if opt.reuse:
        data = {k: load(k) for k in COLUMNS}
    else:
        data = parse(opt.from_file) if opt.from_file else run(SHELLS)
        assert [x["m"] for x in data["shells"]] == list(SHELLS)
        for k, v in data.items():
            save(k, v)
    a, b = summarize(data)
    save("summary", a)
    save("blocks", b)
    evaluate(a, b)
