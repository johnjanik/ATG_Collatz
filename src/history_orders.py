"""Optional numerical search for the fixed schedules. Verification is rational."""

import csv
import sys
from math import log2

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

from check_increments import read
from history_arrays import UNIT


def schedules(extra=()):
    p = 1 / log2(3)
    d = -p * log2(p) - (1 - p) * log2(1 - p)
    rho = p * log2(0.636 / 0.364)
    choices = [(l, u, r, log2(a / b) / r) for l, u, r, a, b in read("height_pressure")]
    choices += [
        (l, u, r, log2(a / UNIT) / r) for l, u, r, num, a in read("history_arrays")
    ]
    choices.extend(extra)
    choices.append((2, 6293071, 64, 0.004899))
    params = []
    for l, u, r, rate in choices:
        tau = u / 10**7
        t = 9 * p * log2(tau / (1 - tau))
        params.append((8 / l, t, 9 * (1 + log2(1 - tau)) + t - rate / l - (1 - d)))
    c, t, a = np.array(params).T
    vertices = [(18.982, 0), (15.23, (18.982 - 15.23) / 29.2), (15.23, 0.13)]
    for critical in (0, 1):
        for n in range(5, 20):
            # Unknowns are the mixtures, the multiplier gamma and the guaranteed saving.
            rows = 2 * n + 6
            mat = np.zeros((rows, n + 1, len(a)))
            bounds = np.zeros(rows)
            extra = np.zeros((rows, 2))
            mat[0] = c
            bounds[0] = 8 - 1e-5
            for i in range(1, n + 1):
                mat[i, i] = t + c - a
                mat[i, i - 1] = -t
                extra[i, 0] = 1
                bounds[i] = -1e-5
            mat[n + 1, n - 1] = a
            extra[n + 1, 0] = -1
            bounds[n + 1] = -1e-5
            for j, (height, y) in enumerate(
                [vertices[0]] * 3 if critical else vertices, n + 2
            ):
                mat[j] = -a
                mat[j, n] -= y * (t + c - a)
                extra[j] = n - height, 1
                bounds[j] = -y * rho
            eq = n + 5
            for i in range(n + 1):
                mat[eq + i, i] = 1
                bounds[eq + i] = 1
            A = csr_matrix(np.column_stack((mat.reshape(rows, -1), extra)))
            goal = np.zeros(A.shape[1])
            goal[-1] = -1
            res = linprog(goal, A[:eq], bounds[:eq], A[eq:], bounds[eq:])
            assert res.success
            scale = 10**8
            gamma = round(res.x[-2] * scale)
            for i, weights in enumerate(res.x[:-2].reshape(n + 1, -1)):
                numerators = np.rint(scale * weights).astype(int)
                numerators[weights.argmax()] += scale - numerators.sum()
                for j in numerators.nonzero()[0]:
                    yield critical, n, gamma, i, numerators[j], *choices[j][:3]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        ["critical", "blocks", "gamma_e8", "i", "mix_e8", "order", "tilt_e7", "depth"]
    )
    writer.writerows(schedules())
