"""Upper-tail signed split scores in the original eight blocks."""

from collections import Counter

import parity_splits as p


def path_scores(hist, l, order):
    scores = {}

    def descend(words, remaining, stack):
        if not words:
            return
        if len(stack) == (24 * l + 24) // 25:
            for w in words:
                scores[w] = sorted(stack, reverse=True)[(l + 249) // 250 - 1]
            return
        size = sum(hist[w] for w in words)

        def odd(i):
            return sum(hist[w] for w in words if (w >> i) & 1)

        if order == 2:
            b, i = min((odd(i), i) for i in remaining)
        else:
            i = (max if order else min)(remaining)
            b = odd(i)
        above = max(0, 2 * b - size) << len(stack)
        for e in range(2):
            descend(
                [w for w in words if ((w >> i) & 1) == e],
                remaining - {i},
                stack + [above],
            )

    descend(list(hist), set(range(l)), [])
    return scores


def compute(data):
    ns = {z["m"]: z["N"] for z in data["shells"]}
    res = []
    for (m, j), v in p.grouped(data["words"]).items():
        n = ns[m]
        l = m * (j + 1) // 4 - m * j // 4
        hist = {r["word"]: r["n"] for r in v if r["n"]}
        high = {r["word"]: r["high"] for r in v}
        readings = [path_scores(hist, l, a) for a in range(3)]
        kv = Counter()
        for x, d in hist.items():
            f, r, g = (a[x] for a in readings)
            for key, s in zip(
                ("forward", "reverse", "adaptive", "two", "three"),
                (f, r, g, min(f, r), min(f, r, g)),
            ):
                kv[key] += d * s
                kv[key + "_high"] += high[x] * s
                kv[key + "_peak"] = max(kv[key + "_peak"], s)
        res.append(dict(m=m, block=j, N=n, denominator=n * n, **kv))
    return res


if __name__ == "__main__":
    rows = compute({k: p.load(k) for k in ("words", "shells")})
    p.save("scores", rows)
    for m in p.SHELLS:
        print(
            m,
            [
                sum(v[k] for v in rows if v["m"] == m)
                / next(v["denominator"] for v in rows if v["m"] == m)
                for k in ("forward", "reverse", "adaptive", "two", "three")
            ],
        )
