"""Certify degree and population bounds within individual matching block words."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from math import ceil, comb, factorial, isqrt

import intermediate as study
from intermediate_spectrum import SPECTRUM, coefficient

RAW = study.ROOT / "build" / "intermediate-local.raw"
LOCAL = study.DATA / "intermediate_local.csv"
SCREEN = study.DATA / "intermediate_screen.csv"
SCALE = 10**8


@cache
def constants(m, j):
    a, width, L = study.mask_weights(m, j)
    b = (m + 19) // 20
    r = study.threshold(m) + a - 2 * m
    p = a // 2
    cap = sum(
        comb(p, t)
        * comb(L - p, b - t)
        * Q(study.tail(a - 2 * t, r - 2 * t), 2 ** (a - 2 * t))
        for t in range(min(p, b) + 1)
    ) / comb(L, b)
    mass = coefficient(m, j, 0, 0)
    assert mass <= cap <= 1
    return a, 2**width, L, b, cap - mass


def compress(raw, output=LOCAL, pooled=study.DATA / "intermediate_spectrum.csv"):
    """Store per-word integer discrepancies and recover every pooled statistic."""
    with pooled.open() as f:
        terms = [tuple(map(int, row.values())) for row in csv.DictReader(f)]
    observed = {}
    sizes = {}
    for m, j, N, B, s, p, u, n, total, sq in terms:
        observed[m, j, s, p, u] = (n, total, sq)
        sizes[m] = N
    expected = defaultdict(lambda: [0, 0, 0])
    scores = Counter()
    counts = {}
    signs = cache(coefficient)
    with raw.open() as f:
        for row in csv.DictReader(f):
            m, j, x, s, p, u, k, t, v = map(int, row.values())
            h = expected[m, j, s, p, u]
            h[0] += k
            h[1] += t
            h[2] += v
            key = m, j, x
            if not s:
                assert k == 1 and t * t == v and key not in counts
                counts[key] = t
                continue
            a, q, L, b, _ = constants(m, j)
            c = q * (1 << a)
            d = (1 << a) * signs(m, j, p, u)
            assert d.denominator == 1
            d = sizes[m] * d.numerator
            value = c * c * v - 2 * c * d * t + d * d * k
            assert value >= 0
            scores[key] += comb(L - s, b - s) * value
    assert {k: tuple(v) for k, v in expected.items()} == observed
    with output.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["m", "block", "word", "viable", "scaled"])
        for key, n in counts.items():
            w.writerow([*key, n, scores[key]])


def lower_threshold(m):
    # ln(2) > .693147, and all omitted terms of the exponential are positive.
    t = Q(159 * m, 100000) * Q(693147, 1000000)
    return int(SCALE * sum(t**k / factorial(k) for k in range(7)))


def summarize(file=LOCAL):
    rows = defaultdict(list)
    with file.open() as f:
        for z in csv.DictReader(f):
            m, j, x, n, v = map(int, z.values())
            assert x == len(rows[m, j]) and min(n, v) >= 0
            rows[m, j].append((n, v))
    sizes = {}
    with (study.DATA / "intermediate_spectrum.csv").open() as f:
        for row in csv.DictReader(f):
            if row["letters"] == "0":
                sizes[int(row["m"]), int(row["block"])] = (
                    int(row["N"]),
                    int(row["sum"]),
                    int(row["squares"]),
                )
    out = []
    for (m, j), data in rows.items():
        N, total, squares = sizes[m, j]
        a, q, L, b, offset = constants(m, j)
        assert (
            len(data) == q
            and total == sum(n for n, v in data)
            and squares == sum(n * n for n, v in data)
        )
        denom = comb(L, b) * (N << a) ** 2
        threshold = lower_threshold(m)
        bound = 0
        peak = 0
        live = 0
        for n, v in data:
            # Outward rounding to a multiple of 1/SCALE.
            h = Q(q * n, N) + offset
            rad = (4**b - 1) * v * SCALE**2
            root = isqrt(rad // denom)
            top = ceil(SCALE * h) + root + int(root * root * denom < rad)
            peak = max(peak, top)
            if top < threshold or not n:
                continue
            live += 1
            gap = Q(threshold, SCALE) - h
            if gap <= 0:
                bound += n
            else:
                count = Q(N * threshold * v, q * SCALE * denom) / gap**2
                bound += min(n, int(count))
        out.append(
            {
                "m": m,
                "block": j,
                "N": N,
                "words": q,
                "viable": total,
                "threshold_down": threshold,
                "degree_up": peak,
                "possible_words": live,
                "possible_starts": bound,
            }
        )
    return out


def save(regenerate=False):
    if regenerate:
        compress(RAW)
    out = summarize()
    assert [(r["m"], r["block"]) for r in out] == [
        (m, j) for m in SPECTRUM for j in range(8)
    ]
    with SCREEN.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=out[0], lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    for m in SPECTRUM:
        rows = [r for r in out if r["m"] == m]
        print(
            "Local",
            m,
            lower_threshold(m) / SCALE,
            max(r["degree_up"] for r in rows) / SCALE,
            sum(r["possible_words"] for r in rows),
            sum(r["possible_starts"] for r in rows),
        )


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--raw", action="store_true", help="Rebuild local table from scanner sums"
    )
    save(ap.parse_args().raw)
