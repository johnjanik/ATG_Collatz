from core import *
from fractions import Fraction
import gzip
import math


def extract():
    by = defaultdict(lambda: np.zeros(3))
    high = defaultdict(lambda: np.zeros(3))
    near = defaultdict(lambda: np.zeros(3))
    for r in read(OUT / "boundary_atoms.csv"):
        if r["sample"] != "within":
            continue
        j = int(r["window"])
        d = int(r["d"])
        K = int(r["K"])
        key = r["rule"]
        val = np.array(
            [
                float(r[k])
                for k in ("probability", "fixed_local_weights", "boundary_model")
            ]
        )
        by[key, j, d] += val
        if d <= 12:
            high[key, j] += val
        if j == 7:
            R = comb(K - d, 7)
            t = Fraction(comb(K, 7), R) if R else math.inf
            near[key, t] += val
    save(
        "boundary_misses",
        "rule window d observed fixed_local boundary",
        [[*k, *v] for k, v in sorted(by.items())],
    )
    save(
        "boundary_high",
        "rule window observed fixed_local boundary",
        [[*k, *v] for k, v in sorted(high.items())],
    )
    save(
        "boundary_last_steps",
        "rule ratio loss observed fixed_local boundary",
        [[k[0], str(k[1]), log2(k[1]), *v] for k, v in sorted(near.items())],
    )
    H = {}
    rows = []
    with gzip.open(OUT / "loss_steps.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            if (
                r["sample"] == "within"
                and r["population"] == "H"
                and r["window"] == "7"
                and 3.95 < float(r["loss"]) < 4.13
                and float(r["observed"]) > 0.0001
            ):
                t = Fraction(r["ratio"])
                H[t] = r
    for t, r in sorted(H.items()):
        rows.append(
            [
                str(t),
                r["loss"],
                r["observed"],
                r["fixed_total"],
                r["difference_se"],
                *near["P11", t],
            ]
        )
    save("zoom", "ratio loss H fixed_total se_gap P11 fixed_local boundary", rows)


if __name__ == "__main__":
    extract()
