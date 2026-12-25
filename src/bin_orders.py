"""Optional linear search for simultaneous bounds on bins and label gaps.

Verification uses the stored integer multipliers alone. Floating point is used
only to choose candidate multipliers for the directed checks in check_bins.py.
"""

import csv
import sys
from fractions import Fraction as F

SCALE = 10**9
HEADER = [
    "minimum",
    "mix_pct",
    "budget_pct",
    "blocks",
    "gamma_e9",
    "index",
    "source",
    "mass_e9",
    "order",
    "tilt_e5",
]
# Binary correlation estimates proved in the earlier notes.
RATES = {
    (2, 63080): F(".000011"),
    (9, 63150): F(".00172186"),
    (17, 59980): F(".00884417"),
    (18, 59750): F(".00452965"),
    (19, 59420): F(".00923732"),
}
# (minimum weight only, percentage of pair inequality, percentage of its
# entropy budget): upper cost per J in the pair part, after rounding up.
TARGETS = {
    (0, 100, 80): F(".44075"),
    (0, 75, 100): F(".39000"),
    (0, 50, 100): F(".35273"),
    (0, 25, 100): F(".33280"),
    (0, 15, 100): F(".32416"),
    (0, 10, 100): F(".32311"),
    (1, 100, 90): F(".37013"),
    (1, 75, 100): F(".30735"),
    (1, 50, 100): F(".27393"),
    (1, 25, 100): F(".22978"),
    (1, 15, 100): F(".21715"),
    (1, 10, 100): F(".21559"),
    (1, 5, 100): F(".21463"),
    (1, 2, 100): F(".21432"),
}


def search(key, n):
    from math import log2

    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix

    critical, pct, bp = key
    w = pct / 100
    p = 1 / log2(3)
    d = -p * log2(p) - (1 - p) * log2(1 - p)
    rho = p * log2(0.636 / 0.364)
    # source 1 counts pairs, 0 counts single words. Order 0 means the
    # pointwise single-input estimate, also valid on a pair at fixed offset.
    singles = [
        (0, u)
        for u in sorted(
            set(range(50000, 88001, 1000)) | set(range(58000, 71001, 200)) | {63093}
        )
    ]
    choices = [(1, *pair) for pair in [*RATES, *singles]] + [
        (0, *pair) for pair in singles
    ]

    def coefficients(order, u):
        tau = u / 100000
        f = 2 if order else 1
        c = 1 / order if order else 0
        t = f * p * log2(tau / (1 - tau))
        a = f * (1 + log2(1 - tau)) + t - c * float(RATES.get((order, u), 0)) - (1 - d)
        return c, t, a

    c, t, a = np.array([coefficients(l, u) for _, l, u in choices]).T
    vertices = [(18.982, 0), (15.23, (18.982 - 15.23) / 29.2), (15.23, 0.13)]
    rows = 3 * n + 7
    mat = np.zeros((rows, n + 1, len(a)))
    bounds = np.zeros(rows)
    extra = np.zeros((rows, 2))
    mat[0] = c
    bounds[0] = w * (bp / 100 - 1e-5)
    for i in range(1, n + 1):
        mat[i, i] = t + c - a
        mat[i, i - 1] = -t
        extra[i, 0] = 1
        bounds[i] = -1e-6
    mat[n + 1, n - 1] = a
    extra[n + 1, 0] = -1
    bounds[n + 1] = -1e-6
    for j, (height, y) in enumerate([vertices[0]] * 3 if critical else vertices, n + 2):
        mat[j] = -a
        mat[j, n] -= y * (t + c - a)
        extra[j] = n - height, 1
        bounds[j] = -y * rho
    eq = n + 5
    div = len(choices) - len(singles)
    for i in range(n + 1):
        mat[eq + i, i, :div] = 1
        bounds[eq + i] = w
        mat[eq + i + n + 1, i, div:] = 1
        bounds[eq + i + n + 1] = 1 - w
    A = csr_matrix(np.column_stack((mat.reshape(rows, -1), extra)))
    goal = np.zeros(A.shape[1])
    goal[-1] = -1
    res = linprog(goal, A[:eq], bounds[:eq], A[eq:], bounds[eq:])
    assert res.success
    gamma = round(res.x[-2] * SCALE)
    for i, row in enumerate(res.x[:-2].reshape(n + 1, -1)):
        a = np.rint(row * SCALE).astype(int)
        for section, part in [(slice(0, div), pct), (slice(div, None), 100 - pct)]:
            term = a[section]
            term[term.argmax()] += SCALE * part // 100 - term.sum()
        for j in a.nonzero()[0]:
            src, order, u = choices[j]
            yield (*key, n, gamma, i, src, a[j], order, u)


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER)
    for key in TARGETS:
        for t in range(5, 20):
            out.writerows(search(key, t))
