"""Linear witnesses for the upper levels of a fixed completion set.

The optional search uses floating point. Verification uses directed logarithms
and the indicated constraints only, independently of any optimizer.
"""

import csv
import sys
from fractions import Fraction as F
from functools import cache
from itertools import chain
from math import log2

from check_shared import DU, PL, PU, logs

ORDER = 3000
LEVEL = F(".94993")
SCALE = 10**10
HEADER = ["n", "kind", "block", "a_e6", "r_e6", "multiplier_e10"]


@cache
def tangent(a, exact):
    """Lower intercept and lower/upper derivative for psi at a / 10^6."""
    x = F(a, 10**6) if exact else a / 10**6
    assert 0 < x < 1
    if exact:
        lo, hi = logs((1 + x) / (1 - x))
        return logs(1 - x * x)[0] / 2, lo / 2, hi / 2
    v = log2((1 + x) / (1 - x)) / 2
    return log2(1 - x * x) / 2, v, v


def row(n, kind, i, a, r, exact):
    """A linear form bounded above by zero, constant coordinate last."""
    size = n + 1
    if exact:
        f = F
        q = F(ORDER)
        p, dp, d, t = PL, PU - PL, DU, LEVEL
        v = [F(0) for _ in range(4 * size + 3)]
    else:
        f = float
        q = float(ORDER)
        p, dp, d, t = float(PL), float(PU - PL), float(DU), float(LEVEL)
        v = [0.0] * (4 * size + 3)
    m, x, o = -3, -2, -1
    b, y, z, g = i, size + i, 2 * size + i, 3 * size + i

    def mean(l, h):
        # Coefficient on D = (2p-1)B + 2p(y_next-y). All variables >=0.
        v[b] += (2 * p - 1) * l
        v[y] -= 2 * (p + dp) * h
        v[y + 1 if i < n else x] += 2 * p * l

    if kind == 0:
        # Negative lower bound for the required saving, returned for convenience.
        v[o] = q * d - (q - 9) * t
        v[m] = -f(".001")
        v[x] = -1
        v[size + 1] = -q * p * tangent(261859, exact)[1] * 2
        for j in range(1, size):
            v[3 * size + j] = -1
    elif kind == 1:
        v[m], v[x], v[o] = -1, -f("30.2"), f("19.98")
    elif kind == 2:
        v[x], v[o] = 1, -f(".13")
    elif kind == 3:
        v[n - 1], v[o], v[size + n - 1] = 1, -1, -1
    elif kind == 4:
        v[size] = 1
    elif kind in (5, 6):
        s = 1 if kind == 5 else -1
        v[m] = -s
        for j in range(size):
            v[j] = s
    elif kind in (7, 8):
        s = 1 if kind == 7 else -1
        v[n], v[o], v[size + n], v[x] = s, -s, -s, s
    elif kind in (9, 10):
        assert 0 <= i < n - 1
        s = 1 if kind == 9 else -1
        v[b], v[o], v[y] = s, -s, -s
    else:
        assert 0 <= i <= n
        if kind == 11:
            v[z], v[b] = 1, -1
        elif kind == 12:
            mean(1, 1)
            v[b] -= 1
        elif kind in (13, 14):
            # psi(D/B) or psi(sqrt(V/B)), then add entropy lower bound - B
            c, l, h = tangent(a, exact)
            v[o] = t - 1
            if i < n:
                v[y] -= 1
            else:
                v[o] += 1
                v[b] -= 1
            v[b] += c
            if kind == 13:
                mean(l, h)
            else:
                u = f(a) / 10**6
                v[b] += l * u / 2
                v[z] += l / (2 * u)
        elif kind == 15:
            assert i > 0
            c, l, h = tangent(r, exact)
            u = f(a) / 10**6
            assert u > 0
            w = f(r) / 10**6
            v[b] = c + l * w / 2 - h * w / (2 * q * u**2)
            v[z] = -h * w * (q - 1) / (2 * q * u**2)
            mean(l / u, h / u)
            v[g] = -1
        elif kind == 16:
            u = f(a) / 10**6
            mean(2 * u, 2 * u)
            v[b] -= u * u
            v[z] -= 1
        else:
            raise ValueError(kind)
    return v


def verify(table):
    assert all(0 <= i <= n and a >= 0 and r >= 0 for n, _, i, a, r, _ in table)
    assert {r[0] for r in table} == set(range(5, 20))
    assert 1 + F(261859, 10**6) < 2 * PL
    for n in range(5, 20):
        total = row(n, 0, 0, 0, 0, True)
        for j, k, i, a, r, w in table:
            if j != n:
                continue
            assert 1 <= k <= 16 and w > 0
            for b, v in enumerate(row(n, k, i, a, r, True)):
                total[b] -= v * F(w, SCALE)
        upper = total[-1] + 21 * sum(max(x, 0) for x in total[:-1])
        print("Windows, saving in J", n, round(float(-upper), 7))
        assert upper < -F(".02")


def grid(n):
    import numpy as np

    yield from ((i, 0, 0, 0) for i in range(1, 9))
    for i in range(n - 1):
        yield (9, i, 0, 0)
        yield (10, i, 0, 0)
    z = {
        round(1e6 * a)
        for a in chain(
            np.linspace(0.03, 0.98, 10), np.linspace(0.255, 0.27, 10), [0.26186]
        )
    }
    x = {
        round(1e6 * a)
        for a in chain(np.linspace(0.02, 0.98, 10), np.linspace(0.91, 0.999, 10))
    }
    for i in range(n + 1):
        yield (11, i, 0, 0)
        yield (12, i, 0, 0)
        for a in sorted(z):
            yield (13, i, a, 0)
            yield (14, i, a, 0)
            yield (16, i, a, 0)
            if i > 0:
                u = round(np.sqrt((10**12 + (ORDER - 1) * a * a) / ORDER))
                for r in sorted(x):
                    yield (15, i, u, r)


def search(n):
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix

    keys = list(grid(n))
    a = csr_matrix([row(n, *key, False) for key in keys])
    c = row(n, 0, 0, 0, 0, False)
    # Solve the dual directly. The constant term must be <= -.025.
    res = linprog(
        [1] * len(keys), A_ub=-a.T, b_ub=[-v for v in c[:-1]] + [-c[-1] - 0.025]
    )
    assert res.success, res.message
    for key, value in zip(keys, res.x):
        w = round(SCALE * value)
        if w:
            yield (n, *key, w)


if __name__ == "__main__":
    table = [r for n in range(5, 20) for r in search(n)]
    dest = csv.writer(sys.stdout, lineterminator="\n")
    dest.writerow(HEADER)
    dest.writerows(table)
