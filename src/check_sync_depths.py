"""Validate the exploratory pair test by affine numerators and integer inequalities."""

from collections import Counter, defaultdict
from fractions import Fraction as F

from check_shared import PL, PU, entropy
from entrance_pasts import read
from entrance_shells import SIDES
from sync_depths import DEPTHS


def offsets(m, n):
    t = 2 * m - 69 * m // 100
    y, w, c = n, 0, 0
    result = []
    for i in range(t):
        if y & 1:
            w += 1
            c = 3 * c + (1 << i)
            y = y + (y + 1) // 2
        else:
            y //= 2
        if i + 1 in (t // 4, t // 2, t):
            assert (y << (i + 1)) == 3**w * n + c
            result.append((w, c))
    return w, y, result[:2]


def verify():
    rows = defaultdict(Counter)
    for m, x, y in (r.values() for r in read(SIDES)):
        u, px, left = offsets(m, x)
        v, py, right = offsets(m, y)
        assert u == v
        b = rows[m, int(px == py)]
        b["pairs"] += 1
        t = 2 * m - 69 * m // 100
        if [e for e, c in left] != [e for e, c in right]:
            continue
        b["weights"] += 1
        orders = []
        for (w, c), (_, d), i, prev in zip(left, right, (t // 4, t // 2), (0, t // 4)):
            top = max(q for q in range(4 * m) if 3**q <= 1 << (m + 2 * i))
            j = w - ((top - u) // 2)
            assert 0 <= j <= w and 3 ** (w - j) >= 1 << prev
            delta = 3**w * (x - y) + c - d
            assert delta
            h = 0
            while not delta % 3:
                delta //= 3
                h += 1
            assert (h >= j) == ((c - d) % 3**j == 0)
            orders.append((h, j))
        b["disjoint"] += 1
        b["a_only"] += orders[0][0] >= orders[0][1]
        b["c_only"] += orders[1][0] >= orders[1][1]
        b["saturated"] += all(h >= j for h, j in orders)
        for k in range(1, 9):
            b[f"j{k}"] += min(h for h, j in orders) >= k
    for r in read(DEPTHS):
        expected = rows.pop((r.pop("m"), r.pop("merged")))
        assert all(v == expected[k] for k, v in r.items())
    assert not rows
    # Prefix bounds, independent of the side census.
    assert F(".38") + F(".62") * entropy(F(5, 620), 0) < F(".423")
    assert F(".448") * entropy(F(349, 448), 0) + F(".002") < F(".344")
    assert F(".30") * (1 - entropy(PL, 0)) > F(".015")
    assert F(".79193428") - F(".05") * F("1.977861") - F(".69") * entropy(PL, 0) > F(
        ".0375719"
    )
    assert F("1.45") * PU - F(".615") < F(".30")
    assert F(".30") * 22 / 17 < F(".39")
    assert F(".998") - F(".05") * 2 - F(".69") * entropy(PL, 0) > F(".242")
    assert F(".0375719") - F(".95") * F(".933472") * F(".03") > F(".01096")
    print("Affine numerator replay, depth tests and rate margins passed")


if __name__ == "__main__":
    verify()
