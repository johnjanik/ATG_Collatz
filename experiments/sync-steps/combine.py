"""One ordinary CSV with every distinct step and the two full-path comparisons."""

from core import OUT, save
import gzip, csv


def rows(fn):
    with gzip.open(OUT / (fn + ".csv.gz"), "rt") as f:
        yield from csv.DictReader(f)


def collect():
    keys = {(r["sample"], r["window"], r["ratio"]): r for r in rows("full_steps")}
    out = []
    for r in rows("loss_steps"):
        if r["sample"] != "within" or r["population"] != "H":
            continue
        j, t = r["window"], r["ratio"]
        row = [
            j,
            t,
            r["loss"],
            r["number_of_cells"],
            r["pairs"],
            r["observed"],
            r["fixed_total"],
            r["difference_se"],
        ]
        for sample in ["within", "F"]:
            path = keys.pop((sample, j, t))
            row.extend([path[k] for k in ("observed", "weights", "residues")])
        out.append(row)
    assert not keys
    save(
        "H_steps",
        "window ratio loss_bits cells H_pairs H_observed H_total_weight H_gap_se mod6_observed mod6_window_weights mod6_with_residues F_mod6_observed F_mod6_window_weights F_mod6_with_residues",
        out,
    )


if __name__ == "__main__":
    collect()
