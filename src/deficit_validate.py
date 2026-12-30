"""Four prospective validation batches at m=60, independent of the first study."""

import argparse

from deficit_certificates import bounds
from deficit_sample import ROOT, draw, load, read, run, save

FOLDS = (2, 3, 4, 5)


def validation(sample, gap):
    summary, proof = bounds(sample, gap)
    x = summary[0]
    k = sum("9720" in z["edges"].split() for z in proof)
    return summary, proof, (x["gaps"] >= 250, x["share_ppm"] >= 30000, k >= 150)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--rescore", action="store_true")
    if not parser.parse_args().rescore:
        file = ROOT / "build/deficit-validation.csv"
        run(((60, i, draw(60, i)) for i in FOLDS), file)
        tables = read(file)
        for key, rows in tables.items():
            save("validation_" + key, rows)
    summary, proof, tests = validation(
        load("validation_sample"), load("validation_gap")
    )
    save("validation_bounds", summary)
    save("validation_certificates", proof)
    print(summary, tests)
