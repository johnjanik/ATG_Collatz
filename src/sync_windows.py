"""Exploratory minimum Hamming distances over one or two earlier parity intervals."""

from collections import Counter
from functools import lru_cache

from entrance_pasts import read
from entrance_shells import SIDES, write
from joint_selections import DATA
from sync_pasts import checkpoint

WINDOWS = DATA / "sync_windows.csv"


@lru_cache(None)
def ceilings(t):
    return [(3**j - 1).bit_length() for j in range(3 * t + 1)]


def distances(m, x, y, u):
    t = 2 * m - 69 * m // 100
    alpha = ceilings(t)
    n = [0]
    w = []
    a = b = 0
    for _ in range(t):
        w.append(max(a, b))
        n.append(n[-1] + ((x ^ y) & 1))
        a += x & 1
        b += y & 1
        x = x // 2 if not x & 1 else x + (x + 1) // 2
        y = y // 2 if not y & 1 else y + (y + 1) // 2
    assert a == b == u and x != y
    # A single [i,j) must have j >= alpha*(u+W_i) - m.
    one = t
    for i, wi in enumerate(w):
        j = alpha[u + wi] - m
        if j <= t:
            assert j > i
            one = min(one, n[j] - n[i])
    two = one
    # With [i,j) then [h,l) require j+l >= alpha*(u+W_i+W_h) - m.
    # Nonpositive contributions cannot improve the one-interval minimum.
    for h, wh in enumerate(w):
        if not two:
            break
        for i in range(h):
            total = alpha[u + w[i] + wh] - m
            if total > t + h:
                break
            for j in range(max(i + 1, total - t), h + 1):
                end = max(h + 1, total - j)
                two = min(two, n[j] - n[i] + n[end] - n[h])
    return one, two


def rows():
    for row in read(SIDES):
        m, x, y = row.values()
        p, u, left = checkpoint(m, x)
        q, v, right = checkpoint(m, y)
        assert u == v
        if p != q and all(a == b for (a, _), (b, _) in zip(left, right)):
            yield m, x, y, u


if __name__ == "__main__":
    freq = Counter()
    for m, x, y, u in rows():
        d, e = distances(m, x, y, u)
        assert 0 <= e <= d
        freq[m, d, e] += 1
    write(
        WINDOWS,
        "m one up_to_two pairs",
        [[m, d, e, n] for (m, d, e), n in sorted(freq.items())],
    )
    for m in (37, 38):
        for k in (1, 2):
            c = Counter()
            for r, n in freq.items():
                if r[0] == m:
                    c[r[k]] += n
            print(m, k, sorted(c.items()))
