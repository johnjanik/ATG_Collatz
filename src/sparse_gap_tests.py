"""Audit the arithmetic sign and exact positive/negative gap matching."""

from collections import defaultdict

import sparse_siblings as study


def phase(m, end, r):
    # b is the absolute start time of the first or last quarter.
    # The probe is that quarter's final query.
    k = (2 * m + m // 16 if not end else 4 * m) - 3 * m // 4
    q = 1 << k
    return pow(3, r, q), q


def shift(a, q):
    # First positive shift that is within 1/16 of the antipode.
    # Use a pigeonhole bound to avoid searching to the full period.
    distance, y = min((min(i * a % q, (-i * a) % q), i) for i in range(1, 17))
    bound = y * ((q // 2 + distance // 2) // distance)
    return next(k for k in range(1, bound + 1) if abs((a * k % q) - q // 2) <= q // 16)


def transport(dist, sign, radius):
    """Twice the matched opposite-sign mass within a gap distance."""
    left = [[v, dist[v]] for v in sorted(dist) if sign(v) == 1]
    right = [[v, dist[v]] for v in sorted(dist) if sign(v) == -1]
    i = j = flow = 0
    while i < len(left) and j < len(right):
        if left[i][0] + radius < right[j][0]:
            i += 1
        elif right[j][0] + radius < left[i][0]:
            j += 1
        else:
            x = min(left[i][1], right[j][1])
            left[i][1] -= x
            right[j][1] -= x
            flow += 2 * x
            i += not left[i][1]
            j += not right[j][1]
    return flow


def analyze(rows):
    bins = defaultdict(dict)
    for x in rows:
        m, end, r, g = (x[k] for k in ("m", "end", "weight", "g"))
        assert g not in bins[m, end, r]
        bins[m, end, r][g] = x
    result = []
    for (m, end, r), data in sorted(bins.items()):
        a, q = phase(m, end, r)
        k = shift(a, q)
        assert 16 * abs(a * k % q - q // 2) <= q

        def sign(g, a=a, q=q):
            return 1 if 4 * abs(a * g % q - q // 2) > q else -1

        dist = {}
        for g, x in data.items():
            # All directly counted pairs of one positive gap must agree
            # on the arithmetic sign, across all w, parents and bins.
            assert min((2 * a * g) % (q), (-2 * a * g) % q) * 4 < q
            assert x["same"] == x["count"] * (sign(g) == 1)
            assert sign(g + k) == -sign(g)
            if g:
                assert not (x["count"] % 2 or x["scaled"] % 2)
                dist[g] = dist[-g] = x["scaled"] // 2
            else:
                dist[0] = x["scaled"]

        def measures(dist, sign, k):
            total = sum(dist.values())
            signed = sum(sign(g) * v for g, v in dist.items())
            matched = sum(min(v, dist.get(g - k, 0)) for g, v in dist.items())
            assert abs(signed) <= total - matched
            return total, signed, matched

        total, signed, matched = measures(dist, sign, k)
        assert signed >= 0
        diag = dist.pop(0)
        off, excess, matched_off = measures(dist, sign, k)
        assert off + diag == total and diag + excess == signed
        nearby = transport(dist, sign, 1 << (m // 8))
        free = transport(dist, sign, 1 << (m + 1))
        assert nearby <= free == off - abs(excess)
        result.append(
            {
                "m": m,
                "end": end,
                "weight": r,
                "shift": k,
                "gaps": len(data) - 1,
                "pairs": sum(x["count"] for x in data.values()),
                "rows": data[0]["count"],
                "total": total,
                "diagonal": diag,
                "signed": signed,
                "matched": matched,
                "matched_off": matched_off,
                "nearby": nearby,
                "free": free,
            }
        )
    return result


def report(data):
    for m in study.SHELLS:
        for e in range(2):
            rr = [x for x in data if (x["m"], x["end"]) == (m, e)]

            def add(k, rr=rr):
                return sum(x[k] for x in rr)

            tot, diag, energy = map(add, ("total", "diagonal", "signed"))
            print(
                m,
                e,
                add("pairs"),
                add("rows"),
                max(x["shift"] for x in rr),
                *(
                    round(x, 8)
                    for x in [
                        diag / tot,
                        energy / tot,
                        add("matched") / tot,
                        add("matched_off") / (tot - diag),
                        (energy - diag) / (tot - diag),
                        add("nearby") / (tot - diag),
                        add("free") / (tot - diag),
                    ]
                ),
            )


if __name__ == "__main__":
    out = analyze(study.load("gaps"))
    study.save("matching", out)
    report(out)
