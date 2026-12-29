"""Count simultaneous mod-4 agreements, keeping the two terminal integers.

The driver uses integer thresholds for the shell, the continuation event and
the floor. Build build/run_agreements first. All decimals are for display.
"""

import argparse
import csv
import subprocess
from contextlib import ExitStack
from fractions import Fraction as F
from math import comb, log2
from pathlib import Path

from continuation_pairs import inputs

ROOT = Path(__file__).resolve().parents[1]
FILES = {
    "moments": "m eligible heavy retained retained_heavy b merged marked_sum marked_merged D_eligible D_retained rate_retained D_band E_binary F_quaternary",
    "joint": "m agreements equal_blocks distinct_terminal same_terminal",
    "projections": "m first second ordered",
    "windows": "m cut length distinct_terminal same_terminal",
}


def run(top, quad):
    raw = iter(inputs(top))
    query = [next(raw), quad, *raw]
    return subprocess.run(
        [ROOT / "build/run_agreements"],
        input=" ".join(map(str, query)) + "\n",
        check=True,
        capture_output=True,
        text=True,
    ).stdout


def decimal(x):
    return f"{float(x):.12f}"


def summarize(m, counts, hist, projections, full):
    n, heavy, size, kept_heavy = counts
    b = (m + 19) // 20
    assert 1 <= b <= 2
    marked = sum(v for (a, c), v in projections.items() if (a == c) == (b == 1))
    denom = comb(m, b) * n * n
    merged = sum(y for _, y in hist.values())
    equal = sum(comb(c, b) * y for (_, c), (_, y) in hist.items())
    assert 0 <= equal <= marked
    e = f = middle = ""
    if full:
        assert sum(x + y for x, y in hist.values()) == size**2
        for k in (1, 2):
            assert sum(comb(c, k) * (x + y) for (_, c), (x, y) in hist.items()) == sum(
                v for (i, j), v in projections.items() if (i == j) == (k == 1)
            )
        middle = decimal(
            F(
                4**b
                * sum(
                    comb(c, b) * x
                    for (_, c), (x, _) in hist.items()
                    if 287 * m < 1000 * c < 870 * m
                ),
                denom,
            )
        )
        binary = sum(
            41**a * 39 ** (2 * m - a) * (x + y) for (a, _), (x, y) in hist.items()
        )
        quat = sum(43**c * 39 ** (m - c) * (x + y) for (_, c), (x, y) in hist.items())
        assert binary <= quat * 40**m
        e = decimal(F(binary, n * n * 40 ** (2 * m)))
        f = decimal(F(quat, n * n * 40**m))
    d = F(4**b * marked, denom)
    normalized = d * F(n * n, size**2)
    assert normalized >= 1
    return (
        m,
        n,
        heavy,
        size,
        kept_heavy,
        b,
        merged,
        marked,
        equal,
        decimal(d),
        decimal(normalized),
        decimal(log2(normalized) / m),
        middle,
        e,
        f,
    )


def save(text, top, quad, out):
    out.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        outputs = {}
        for name, columns in FILES.items():
            stream = stack.enter_context(
                (out / f"run_{name}.csv").open("w", newline="")
            )
            outputs[name] = csv.writer(stream, lineterminator="\n")
            outputs[name].writerow(columns.split())
        m = 7
        proj, hist, counts, cut = {}, {}, [], -1
        for line in text.splitlines() + ["M " + str(top + 1)]:
            key, *args = line.split()
            args = list(map(int, args))
            if key == "M":
                if m >= 8:
                    assert len(proj) == m * (m + 1) // 2 and cut == 2 * m - max(
                        1, m // 10
                    )
                    row = summarize(m, counts, hist, proj, m <= quad)
                    outputs["moments"].writerow(row)
                t, *counts = args
                assert t == m + 1
                m = t
                proj = {}
                hist = {}
                cut = -1
            elif key == "H":
                a, c, x, y = args
                assert (a, c) not in hist and 2 * c <= a <= m + c
                hist[a, c] = x, y
                outputs["joint"].writerow((m, a, c, x if m <= quad else "", y))
            elif key == "P":
                i, j, v = args
                assert (i, j) not in proj and 0 <= i <= j < m
                proj[i, j] = v
                outputs["projections"].writerow((m, i, j, v))
            else:
                assert key == "R"
                t, k, x, y = args
                assert (
                    t == cut + 1
                    and k == max(1, m // 10)
                    and 0 <= x + y <= counts[2] ** 2
                )
                cut = t
                outputs["windows"].writerow((m, t, k, x, y))
    print(
        f"Wrote exact projections and runs through m={top}, with full joint counts through m={min(quad, top)}."
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--max-m", type=int, default=34, choices=range(8, 35))
    ap.add_argument("--quadratic-through", type=int, default=28, choices=range(29))
    ap.add_argument("--out", type=Path, default=ROOT / "build")
    options = ap.parse_args()
    save(
        run(options.max_m, options.quadratic_through),
        options.max_m,
        options.quadratic_through,
        options.out,
    )
