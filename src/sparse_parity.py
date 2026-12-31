"""Score the registered parity forecasts using integers before display rounding."""

import csv
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache
from math import comb, prod
from pathlib import Path

from post_mark import high_cut, write_csv

ROOT = Path("data")
SHORT = tuple(range(18, 31, 2))
LONG = (1000, 2000, 3000, 4000, 6000, 8000)
FILENAME = "sparse_parity_"


def read(label):
    with (ROOT / (FILENAME + label + ".csv")).open() as f:
        yield from csv.DictReader(f)


def key(r):
    return (int(r["m"]), r["kind"], int(r["batch"]))


def distributions():
    pops = {key(r): r for r in read("populations")}
    assert set(pops) == {(m, "shell", 0) for m in SHORT} | {
        (m, "slice", b) for m in LONG for b in range(2)
    } | {(m, "family", b) for m in LONG for b in range(16)}
    h = defaultdict(Counter)
    for r in read("histograms"):
        i = key(r)
        a = int(r["weight"])
        assert 0 <= a <= 2 * i[0] and a not in h[i]
        h[i][a] = int(r["rows"])
    for i, p in pops.items():
        assert h[i].total() == int(p["eligible"])
    masks = defaultdict(list)
    for row in read("masks"):
        i = key(row)
        assert int(row["mask_id"]) == len(masks[i])
        mask = tuple(map(int, row["positions"].split()))
        assert (
            len(mask)
            == len(set(mask))
            == (2 if i[1] == "shell" else 2 * (i[0] // 1000))
        )
        assert 0 <= min(mask) <= max(mask) < 2 * i[0]
        v = int(row["sign_sum"])
        assert abs(v) <= h[i].total() and (v - h[i].total()) % 2 == 0
        masks[i].append((mask, v))
    for m in LONG:
        assert [x for x, _ in masks[m, "slice", 0]] == [
            x for x, _ in masks[m, "slice", 1]
        ]
        h[m, "pool", -1] = sum((h[m, "family", i] for i in range(16)), Counter())
    return h, masks, pops


@lru_cache(None)
def coeff(n, j, a):
    return sum((-1) ** r * comb(a, r) * comb(n - a, j - r) for r in range(j + 1))


def D(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def score(m, kind, batch, hist, j):
    N = hist.total()
    n = 2 * m
    den = N * comb(n, j)
    k = high_cut(m)
    num = Counter()
    for a, c in hist.items():
        v = c * coeff(n, j, a)
        num["left" if a < m else "right" if a > m else "middle"] += v
        num["pos" if v >= 0 else "neg"] += v
    S = num["pos"] + num["neg"]
    A = num["pos"] - num["neg"]
    assert S == num["left"] + num["right"] + num["middle"]
    data = dict(
        m=m,
        kind=kind,
        batch=batch,
        j=j,
        M=N,
        high=sum(c for a, c in hist.items() if a >= k),
        reflected=sum(c for a, c in hist.items() if a <= n - k),
        numerator=S,
        denominator=den,
        **{k + "_num": num[k] for k in ("pos", "neg", "left", "middle", "right")},
    )
    extra = ["signed", "absolute", "Z", "scaled", "scaled_abs"]
    if not N:
        return data | dict.fromkeys(extra, ""), None
    avg = F(S, den)
    absolute = F(A, den)
    scale = F(115, 1000) ** j
    with localcontext() as ctx:
        ctx.prec = 19
        data.update(
            signed=D(avg),
            absolute=D(absolute),
            Z=D(avg) * Decimal(den).sqrt(),
            scaled=D(avg / scale),
            scaled_abs=D(absolute / scale),
        )
    return data, (avg, absolute, scale)


def run():
    h, masks, _ = distributions()
    scores, stats = [], []
    tests = [True] * 5
    signs = set()
    families = defaultdict(list)
    for (m, kind, batch), hist in sorted(h.items()):
        N = hist.total()
        js = [0, 2, 4, 6] if kind == "shell" else [2 * (m // 1000)]
        for j in js:
            r, results = score(m, kind, batch, hist, j)
            scores.append(r)
            if results is None:
                assert kind == "family"
                continue
            avg, absolute, scale = results
            if kind == "slice":
                assert N == 8192
                tests[1] &= avg**2 * N * comb(2 * m, j) < 36
                signs.add((avg > 0) - (avg < 0))
                tests[2] &= r["high"] == r["reflected"] == 0 and 20 * absolute < scale
            if kind == "family":
                families[m].append(avg)
            if kind == "pool":
                tests[4] &= 100 * abs(avg) < scale
            if kind == "shell" and j != 2:
                continue
            if kind not in ("slice", "shell"):
                continue
            vs = [v for _, v in masks[m, kind, batch]]
            q = len(vs)
            assert q == (comb(2 * m, 2) if kind == "shell" else 256)
            scaled = F(sum(v * v for v in vs), N * q)
            av = F(sum(vs), N * q)
            avabs = F(sum(map(abs, vs)), N * q)
            neg = sum(v < 0 for v in vs)
            pos = sum(v > 0 for v in vs)
            if kind == "shell":
                assert av == avg
                if m >= 26:
                    tests[0] &= (
                        F(".75") < scaled < F("1.5") and min(neg, pos) * 100 >= 35 * q
                    )
            else:
                tests[3] &= F(".6") < scaled < F("1.5") and avabs > 10 * abs(avg)
            with localcontext() as ctx:
                ctx.prec = 19
                stats.append(
                    {
                        "m": m,
                        "kind": kind,
                        "batch": batch,
                        "j": j,
                        "M": N,
                        "masks": q,
                        "positive": pos,
                        "negative": neg,
                        "zero": q - pos - neg,
                        "scaled_square": D(scaled),
                        "mean": D(av),
                        "mean_absolute": D(avabs),
                        "maximum_absolute": D(F(max(map(abs, vs)), N)),
                    }
                )
    tests[1] &= {-1, 1} <= signs
    for m in LONG:
        vs = families[m]
        tests[4] &= len(vs) >= 12 and min(vs) < 0 < max(vs)
    return scores, stats, tests


@lru_cache(None)
def hahn(k, d):
    assert 0 <= d < k
    A = prod((F(k + r, k - r) for r in range(1, d + 1)), start=F(1))
    newton = tuple(
        F((-1) ** (d - r) * comb(d, r) * comb(d + r, r), comb(k - 1, r)) / A
        for r in range(d + 1)
    )
    return A, newton


def parity_weights(n, newton):
    return tuple(
        sum(
            c * comb(n, r) * comb(r, i) * (-1) ** i / 2**r
            for r, c in enumerate(newton)
            if r >= i
        )
        for i in range(len(newton))
    )


def filters():
    # Exploratory, scored separately from all five forecasts.
    h, _, _ = distributions()
    result = []
    for (m, kind, batch), hist in sorted(h.items()):
        if kind not in ("slice", "pool") or not hist:
            continue
        d = 2 * (m // 1000)
        k = high_cut(m)
        n = 2 * m
        A, newton = hahn(k, d)
        weights = parity_weights(n, newton)
        N = hist.total()
        estimate = (
            sum(
                c * sum(comb(a, r) * v for a, v in hist.items())
                for r, c in enumerate(newton)
            )
            / N
        )
        C = [
            F(sum(coeff(n, i, a) * v for a, v in hist.items()), N * comb(n, i))
            for i in range(d + 1)
        ]
        parts = [w * x for w, x in zip(weights, C)]
        assert sum(parts) == estimate
        with localcontext() as ctx:
            ctx.prec = 19
            result.append(
                {
                    "m": m,
                    "kind": kind,
                    "batch": batch,
                    "k": k,
                    "d": d,
                    "M": N,
                    "numerator": estimate.numerator,
                    "denominator": estimate.denominator,
                    "mean": D(estimate),
                    "A": D(A),
                    "low_bound": D(k / ((2 * d + 1) * A)).sqrt(),
                    "constant": D(weights[0]),
                    "terms_l1": D(sum(map(abs, parts))),
                    "coefficients_l1": D(sum(map(abs, weights))),
                }
            )
    return result


def fair_diagnostics():
    """Exploratory fair Krawtchouk variance beyond each observed width."""
    h, _, _ = distributions()
    out = []
    for m in LONG:
        n = 2 * m
        j = 2 * (m // 1000)
        for tag, hist in (
            ("slices", h[m, "slice", 0] + h[m, "slice", 1]),
            ("pool", h[m, "pool", -1]),
        ):
            gap = max(abs(a - m) for a in hist)
            weight = 1
            fair = var = 0
            for a in range(m - gap + 1):
                fair += weight
                var += weight * coeff(n, j, a) ** 2
                weight = weight * (n - a) // (a + 1)
            with localcontext() as ctx:
                ctx.prec = 19
                out.append(
                    {
                        "m": m,
                        "kind": tag,
                        "j": j,
                        "M": hist.total(),
                        "gap": gap,
                        "hits": hist[m - gap] + hist[m + gap],
                        "fair_probability": D(F(2 * fair, 2**n)),
                        "fair_second_moment": D(F(2 * var, 2**n * comb(n, j))),
                    }
                )
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    scores, stats, tests = run()
    print("Forecasts", tests)
    for r in scores:
        if r["kind"] not in ("pool", "slice"):
            continue
        print(
            *(r[k] for k in ["m", "kind", "batch", "M", "j", "high", "reflected"]),
            *(f"{float(r[k]):.6g}" for k in ("Z", "scaled", "scaled_abs")),
        )
    for r in stats:
        print(
            *(r[k] for k in ("m", "batch", "positive", "negative", "zero")),
            *(
                round(float(r[k]), 6)
                for k in ("scaled_square", "mean_absolute", "maximum_absolute")
            ),
        )
    write_csv(ROOT / (FILENAME + "scores.csv"), scores)
    write_csv(ROOT / (FILENAME + "selector_stats.csv"), stats)
    write_csv(ROOT / (FILENAME + "filters.csv"), filters())
    write_csv(ROOT / (FILENAME + "fair.csv"), fair_diagnostics())
