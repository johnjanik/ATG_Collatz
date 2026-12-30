"""Independent checks of the common rotation and all prior phase restrictions."""

from itertools import pairwise
from math import lcm

from deficit_explore import goal
from deficit_sample import save


def example(m):
    for n in range(1 << m, 2 << m):
        x = n
        w = 0
        path = []
        for i in range(4 * m):
            path.append((x, w))
            w += x % 2
            x = (3 * x + 1) // 2 if x % 2 else x // 2
            if i < 2 * m and 3**w < 1 << (i + 1):
                break
        else:
            r = path[2 * m][1]
            if 3 ** (r - 1) < 1 << (2 * m) and 5 * r < 7 * m and w - r >= goal(m):
                return n, path
    raise ValueError(m)


def intervals(C, bits, qs):
    # Unit is 1/(8*lcm(C)). A bin ending at x uses the value at x.
    mult = lcm(*C)
    M = 8 * mult
    cuts = sorted({x for c in C for x in range(0, M + 1, mult // c)})
    pieces = [
        (l, r)
        for l, r in pairwise(cuts)
        if all(
            (4 * b - ((8 * c * r + M - 1) // M)) % 8 == q
            for c, b, q in zip(C[:-1], bits, qs, strict=True)
        )
    ]
    return M, pieces


def examine(m, depth, brute):
    n, path = example(m)
    t = 3 * m // 4
    L = 1 << (m - t)
    word = []
    qs = []
    answer = []
    r = path[2 * m][1]
    p = 3**r
    eligible = (1 << L) - 1
    for h in range(depth + 1):
        D = 1 << (2 * m + h + 1 - t)
        x, u = path[2 * m + h]
        bit = x % 2
        C = [(1 << (h - j)) * 3 ** (path[2 * m + j][1] - r) for j in range(h + 1)]
        q = (4 * bit - ((8 * (n >> t) * p * C[-1] + D - 1) // D)) % 8
        M, parts = intervals(C, word, qs)
        assert parts
        longest = max(b - a for a, b in parts)
        bins = [0] * 8
        for i in range(L):
            if eligible >> i & 1:
                b = (-8 * (i + L) * p * C[-1] // D) % 8
                bins[b] |= 1 << i
        masks = [a | b for a, b in zip(bins[:4], bins[4:], strict=True)]
        positive = negative = gp = gn = pairs = 0
        for g in range(1, L):
            j = sum((mask & (mask >> g)).bit_count() for mask in masks)
            y = g * p % D
            d = (y + D // 4) % (D // 2) - D // 4
            sign = y < D // 4 or y > 3 * D // 4
            if abs(d) * M < longest * D:
                positive += sign
                negative += not sign
            elif j:
                raise AssertionError((m, h, g))
            if j:
                gp += sign
                gn += not sign
                pairs += j
            if brute:
                ok = True
                for c in C[:-1]:
                    dist = (c * y + D // 2) % D - D // 2
                    ok &= 8 * abs(dist) < D
                last = (C[-1] * y + D // 4) % (D // 2) - D // 4
                assert (ok and 8 * abs(last) < D) == (max(C) * 8 * abs(d) < D)
                count = 0
                if 8 * max(C) * abs(d) < D:
                    for v in range(L, 2 * L - g):
                        z = ((p * v - 1) % D + 1) * M
                        count += any(
                            a * D < min(z, z + d * M) and max(z, z + d * M) <= b * D
                            for a, b in parts
                        )
                assert count == j, (h, g, count, j)
        answer.append(
            {
                "m": m,
                "start": n,
                "h": h,
                "r": r,
                "weight": u - r,
                "bit": bit,
                "q": q,
                "maxC": max(C),
                "arcs": len(parts),
                "grid": M,
                "width": longest,
                "eligible": eligible.bit_count(),
                "positive": positive,
                "negative": negative,
                "active_plus": gp,
                "active_minus": gn,
                "pairs": pairs,
            }
        )
        eligible = bins[q ^ (bit * 4)]
        word.append(bit)
        qs.append(q)
    return answer


if __name__ == "__main__":
    rows = examine(60, 12, False)
    save("windows", rows)
    print(rows[0]["start"])
    for v in rows:
        print(
            *(
                v[k]
                for k in (
                    "h",
                    "maxC",
                    "arcs",
                    "eligible",
                    "positive",
                    "negative",
                    "active_plus",
                    "active_minus",
                    "pairs",
                )
            )
        )
