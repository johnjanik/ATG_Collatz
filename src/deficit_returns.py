"""Exploratory returns to the positive arc and to the sign-reversing arc."""

import itertools
from collections import Counter

from deficit_sample import save
from deficit_windows import example


def encode(indices, centers, weights):
    # Encode the residue of the initial nearest integer after GCD-free scaling.
    mod = 1 << indices[-1]
    value = 0
    for i, j in itertools.pairwise(indices):
        jump = weights[j] - weights[i]
        z = (1 << (j - i)) * centers[j] - 3**jump * centers[i]
        assert 8 * abs(z) < (1 << (j - i)) + 3**jump
        if j - i == 1:
            assert not z
        value -= (1 << i) * z * pow(3, -weights[j], mod)
    assert (centers[0] - value) % mod == 0


def experiment():
    m = 60
    n, path = example(m)
    t = 3 * m // 4
    L = 1 << (m - t)
    b = 2 * m
    r = path[b][1]
    h = 14
    weights = [u - r for _, u in path[b : b + h + 1]]
    p = [3 ** (r + v) for v in weights]
    q = [1 << (b + 1 + j - t) for j in range(h + 1)]
    misses = Counter()
    for g in range(1, L):
        centers = [(g * x + y // 2) // y for x, y in zip(p, q, strict=True)]
        good = [j for j in range(h + 1) if 8 * abs(g * p[j] - q[j] * centers[j]) < q[j]]
        if not good or good[0]:
            continue
        encode(good, centers, weights)
        misses[h + 1 - len(good)] += 1
    rows = [
        {"m": m, "start": n, "h": h, "misses": d, "gaps": misses[d]}
        for d in range(h + 1)
    ]
    states = []
    for j, (_, u) in enumerate(path[b:]):
        y = 1 << (b + 1 + j - t)
        x = 9720 * 3**u
        d = abs((x % y) - y // 2)
        hit = 16 * d <= y
        states.append(
            {
                "m": m,
                "start": n,
                "i": j,
                "r": u,
                "shift": 9720,
                "distance_num": d,
                "distance_den": y,
                "hit": int(hit),
            }
        )
    for a in states:
        for v in states[a["i"] + 1 :]:
            h = v["i"] - a["i"]
            u = v["r"] - a["r"]
            assert a["distance_den"] * v["distance_den"] <= 2 * (
                3**u * a["distance_num"] * v["distance_den"]
                + (1 << h) * v["distance_num"] * a["distance_den"]
            )
    return rows, states


def exhaustive():
    for d in range(1, 100):
        B = (2 ** (d + 1) + 3 ** (d + 1) - 1) // 8
        assert 2 * B + 1 <= 3**d
    for h in range(1, 8):
        for bits in range(1 << h):
            a = [(bits % (1 << i)).bit_count() for i in range(h + 1)]
            for x in range(1 << (h + 3)):
                den = [1 << (j + 3) for j in range(h + 1)]
                num = [x * 3**v for v in a]
                k = [(v + w // 2) // w for v, w in zip(num, den, strict=True)]
                good = [
                    j for j in range(h + 1) if 8 * abs(k[j] * den[j] - num[j]) < den[j]
                ]
                if good and not good[0]:
                    encode(good, k, a)


if __name__ == "__main__":
    a, b = experiment()
    save("returns", a)
    save("shift_path", b)
    print([v["gaps"] for v in a], [v["i"] for v in b if v["hit"]])
