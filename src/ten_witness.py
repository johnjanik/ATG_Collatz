"""Extract all anchors for the largest common high-weight witness and its exact groups."""

import sys
from array import array
from pathlib import Path

from ten_intersections import read, save


def extract(data, raw):
    with (data / "ten_joint.csv").open() as stream:
        from csv import DictReader

        best = max(
            (r for r in DictReader(stream) if r["mode"] == "fixed"),
            key=lambda r: int(r["maximum"]),
        )
    m, f, u, v, a = (int(best[k]) for k in ("m", "prefix", "y1", "y2", "weight"))
    assert (m, f, int(best["color"])) == (96, 1, 1)
    code = [(raw / f"96_{j}.codes").read_bytes() for j in range(3)]
    witness = []
    for r in read(data / "ten_paths.csv"):
        if r["prefix"] != f or r["a"] != a or r["bits"] != 7 or r["q2"] != 3:
            continue
        g, h = abs(r["v"] - u), abs(r["v"] - v)
        if (code[0][g], code[1][g], code[1][h], code[2][h]) == (4, 7, 4, 7):
            witness.append(
                {"v": r["v"], "x": r["x"], "Y": r["Y"], "Z": r["Z"], "g": g, "h": h}
            )
    assert len(witness) == int(best["maximum"])
    save(data / "ten_witness.csv", witness)
    blocks, tests = [], []
    for j in range(3):
        w = array("Q")
        with (raw / f"96_{j}.weights").open("rb") as file:
            w.fromfile(file, 1 << 24)
        wanted = {r[key] for r in witness for key in (["g"], ["g", "h"], ["h"])[j]}
        with (raw / f"96_{j}.groups").open() as file:
            for z, line in enumerate(file):
                pairs = list(map(int, line.split()))
                match = wanted.intersection(pairs[::2])
                if not match:
                    continue
                for i, gap in enumerate(pairs):
                    blocks.append(
                        {
                            "j": j,
                            "group": z,
                            "side": i % 2,
                            "rank": i // 2,
                            "gap": gap,
                            "weight": w[gap],
                        }
                    )
                p = sum(w[g] for g in pairs[::2] if g**1000 > 2 ** (71 * m))
                n = sum(w[g] for g in pairs[1::2])
                for g in sorted(match):
                    tests.append(
                        {
                            "j": j,
                            "group": z,
                            "gap": g,
                            "w": w[g],
                            "P": p,
                            "N": n,
                            "code": code[j][g],
                        }
                    )
                wanted -= match
        assert not wanted
    save(data / "ten_blocks.csv", blocks)
    save(data / "ten_tests.csv", tests)
    print(
        len(witness),
        "common anchors,",
        len(tests),
        "tests,",
        len(blocks),
        "block entries",
    )


if __name__ == "__main__":
    extract(*map(Path, sys.argv[1:]))
