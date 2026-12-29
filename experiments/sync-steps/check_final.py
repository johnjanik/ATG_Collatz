"""Check normalized step masses, independent computations and the finite gap."""

import csv
import gzip
from collections import defaultdict
from fractions import Fraction
from math import comb, isclose
from core import OUT, read

for fn, cols in [
    ("loss_steps", ["observed", "fixed_total"]),
    ("full_steps", ["observed", "weights", "residues"]),
    ("step_cells", ["observed", "fixed_total"]),
]:
    totals = defaultdict(float)
    with gzip.open(OUT / (fn + ".csv.gz"), "rt") as f:
        for row in csv.DictReader(f):
            if fn == "step_cells":
                k, d = int(row["K"]), int(row["d"])
                ratio = (
                    Fraction(comb(k, 7), comb(k - d, 7)) if k - d >= 7 else float("inf")
                )
                assert row["ratio"] == str(ratio)
            for name in cols:
                v = float(row[name])
                assert -1e-14 <= v <= 1 + 1e-14
                totals[
                    (row["sample"], row.get("population", ""), row["window"], name)
                ] += v
    assert all(abs(v - 1) < 1e-10 for v in totals.values())
    print(fn, len(totals), "normalized probability columns")
L = Fraction(comb(58, 7), comb(40, 7))
R = Fraction(comb(57, 7), comb(39, 7))
assert L < R
for k in range(18, 127):
    for d in range(19):
        if k - d >= 7:
            assert not L < Fraction(comb(k, 7), comb(k - d, 7)) < R
for s in ["within", "F"]:
    a = {
        (r["metric"], r["window"]): r
        for r in read(OUT / "full_path.csv")
        if r["sample"] == s
    }
    assert (
        abs(
            float(a["loss", "mean"]["observed"])
            - float(a["terminal_per_test", "all"]["observed"])
        )
        < 1e-12
    )
    if s == "F":
        for r in read(OUT / "holdout.csv"):
            if r["test"] == "mod6_hit":
                assert isclose(
                    float(a["six_plus", r["window"]]["observed"]),
                    float(r["observed"]),
                    abs_tol=1e-12,
                )
    else:
        for r in read(OUT / "boundary_windows.csv"):
            if r["sample"] == "within" and r["rule"] == "P11":
                for key, field in [("one_due", "one_due"), ("loss", "aggregate_loss")]:
                    assert (
                        abs(float(r[field]) - float(a[key, r["window"]]["observed"]))
                        < 1e-10
                    )
        for r in read(OUT / "zoom.csv"):
            if r["ratio"] == "46483/2697":
                assert (
                    abs(float(r["P11"]) - float(a["atom_46483_2697", "7"]["observed"]))
                    < 1e-12
                )
print("Gap and independent P11 results verified")
