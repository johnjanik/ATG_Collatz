"""Delsarte programs for two identical windows. All reported optima use exact certificates."""

import json
import sys
from fractions import Fraction as F
from itertools import accumulate, combinations_with_replacement
from math import comb, log2

from sympy import Matrix, zeros

from johnson_data import ROOT, display, inside, kernel
from post_mark import half_cut, write_csv

THETA = 2 / log2(3) - 0.7
R = 2 * THETA * log2(1.013) + 2 * (1 - THETA) * log2(0.987) - log2(1 + 0.013**2 / 0.12)
BASIS_FILE = ROOT / "johnson_bases.json"


def spectrum(n, k, j, t):
    """Eigenvalue at degree j of the Johnson distance-t adjacency."""
    return sum(
        (-1) ** u * comb(j, u) * comb(k - j, t - u) * comb(n - k - j, t - u)
        for u in range(min(j, t) + 1)
    )


def multiplicity(b, i):
    return comb(b, i) - (comb(b, i - 1) if i else 0)


class Model:
    def __init__(self, b):
        self.b = b
        self.w = w = half_cut(b)
        index = list(combinations_with_replacement(range(b - w + 1), 2))
        self.columns = index[1:]
        self.L = comb(b, w) ** 2
        self.harmonics = [multiplicity(b, i) * multiplicity(b, j) for i, j in index]
        P = [[spectrum(b, w, j, t) for t in range(b - w + 1)] for j in range(b - w + 1)]

        def coeff(i, j, s, t):
            return P[i][s] * P[j][t] + (P[i][t] * P[j][s] if s != t else 0)

        self.A = Matrix(
            [[coeff(i, j, s, t) for s, t in self.columns] for i, j in index]
        )
        self.V = list(map(int, self.A[0, :]))
        assert sum(self.V) == self.L - 1
        for j in range(1, self.A.rows):
            assert sum(self.A[j, :]) == -1

    def objective(self, side):
        return Matrix(
            [
                v * kernel(2 * self.b, 2 * (i + j))
                if inside(2 * self.b, side, 2 * (i + j))
                else 0
                for v, (i, j) in zip(self.V, self.columns)
            ]
        )

    def find_basis(self, M, c, sign, seed=0):
        # HiGHS only proposes a basis. Verification does not use the solver.
        import numpy as np
        from scipy.sparse import csr_matrix

        try:
            from highspy import Highs
            from highspy import HighsBasisStatus as Status
        except ImportError:
            from scipy.optimize._highspy._core import HighsBasisStatus as Status
            from scipy.optimize._highspy._core import _Highs as Highs
        h = Highs()
        for k, v in {
            "solver": "simplex",
            "output_flag": False,
            "presolve": "off",
            "random_seed": seed,
            "dual_feasibility_tolerance": 1e-10,
            "primal_feasibility_tolerance": 1e-10,
        }.items():
            h.setOptionValue(k, v)
        n = self.A.cols
        # Symmetric row and column scaling of the transform.
        row = np.sqrt(np.array(self.harmonics, dtype=float))
        col = np.sqrt(np.array(self.V, dtype=float) * self.L)
        prices = (
            -np.array(c, dtype=float).reshape(-1)
            * sign
            / (col * float(25 ** (2 * self.b)))
        )
        h.addCols(n, prices, np.zeros(n), col / M, 0, [0], [], [])
        B = csr_matrix(np.array(self.A, dtype=float) * row[:, None] / col[None, :])
        lo = -row / M
        lo[0] = (M - 1) / M
        up = np.full(n + 1, np.inf)
        up[0] = lo[0]
        h.addRows(n + 1, lo, up, B.nnz, B.indptr, B.indices, B.data)
        h.run()
        basis = h.getBasis()
        basic = [j for j, s in enumerate(basis.col_status) if s == Status.kBasic]
        upper = [j for j, s in enumerate(basis.col_status) if s == Status.kUpper]
        tight = [j for j, s in enumerate(basis.row_status) if s != Status.kBasic]
        return basic, upper, tight

    def prove(self, M, c, sign, basis):
        basic, upper, tight = basis
        A = self.A
        assert tight[0] == 0 and len(tight) == len(basic)
        assert not (set(basic) & set(upper))
        b = Matrix([M - 1] + [-1] * A.cols)
        y = zeros(A.cols, 1)
        dual = zeros(A.rows, 1)
        for j in upper:
            y[j] = 1
        inv = A.extract(tight, basic).inv(method="DM")
        primal = inv * (b - A * y).extract(tight, [0])
        multipliers = inv.T * (sign * c).extract(basic, [0])
        for j, r in zip(basic, primal):
            y[j] = r
        for i, r in zip(tight, multipliers):
            dual[i] = r
        # Every check is over the rationals. Lower bound constraints have
        # non-positive dual prices for maximization. Price each box exactly.
        assert min(y) >= 0 and max(y) <= 1, "box"
        slack = A * y - b
        assert slack[0] == 0 and min(slack) >= 0, "primal"
        assert max(dual[1:]) <= 0, "prices"
        reduced = sign * c - A.T * dual
        val = c.dot(y)
        assert dual.dot(b) + sum(max(0, v) for v in reduced) == sign * val, "dual"
        return F(val) / (M * 25 ** (2 * self.b))


def solve(regenerate=False):
    bases = {} if regenerate else json.loads(BASIS_FILE.read_text())
    out = []
    for b in range(12, 25, 2):
        model = Model(b)
        m = 2 * b
        for permille in [600, 792]:
            M = 1 << (permille * m // 1000)
            assert M <= model.L
            for side in "UV":
                c = model.objective(side)
                values = []
                for sign in [-1, 1]:
                    key = f"{b}-{permille}-{side}-{sign}"
                    if regenerate:
                        for seed in range(10):
                            basis = model.find_basis(M, c, sign, seed)
                            try:
                                model.prove(M, c, sign, basis)
                                bases[key] = basis
                                break
                            except AssertionError as e:
                                print(key, seed, e, flush=True)
                        assert key in bases
                    values.append(model.prove(M, c, sign, bases[key]))
                base = F(sum(c) * (M - 1), (model.L - 1) * M * 25**m)
                assert values[0] <= base <= values[1]
                if b == 24 and permille == 600:
                    assert values[0] < 1 and values[1] > 2
                if b == 24 and permille == 792 and side == "U":
                    assert values[1] < 2
                row = {
                    "b": b,
                    "w": model.w,
                    "side": side,
                    "permille": permille,
                    "M": M,
                    "ambient": model.L,
                }
                threshold = 2 ** (m * (R + 0.075 * (model.w / b - THETA)))
                for name, val in zip(
                    ["min", "reference", "max"], [values[0], base, values[1]]
                ):
                    row[name + "_raw"] = display(val)
                    row[name + "_ratio"] = format(float(val) / threshold, ".12g")
                print(
                    b,
                    permille,
                    side,
                    *(row[k + "_ratio"] for k in ["min", "reference", "max"]),
                    flush=True,
                )
                out.append(row)
    if regenerate:
        BASIS_FILE.write_text(
            json.dumps(bases, sort_keys=True, separators=(",", ":")) + "\n"
        )
    return out


def rates():
    results = []
    for b in [16, 32, 64, 128, 256, 512, 1024, 2048, 4096]:
        w = half_cut(b)
        terms = [
            comb(w, j) * comb(b - w, j) * kernel(b, 2 * j) for j in range(b - w + 1)
        ]
        sums = [0] + list(accumulate(terms))
        total = sums[-1]
        denom = comb(b, w) * 25**b
        # Open interval in d/(2b), where d=2(i+j).
        lo = b // 8 + 1
        hi = (464 * b - 1) // 1000
        count = sum(
            x * (sums[min(len(terms), hi - i + 1)] - sums[max(0, lo - i)])
            for i, x in enumerate(terms)
            if i <= hi
        )
        assert 0 < count <= total**2
        penalty = 0.075 * (w / b - THETA)
        g = (log2(total) - log2(denom)) / b - penalty
        k = (log2(count) - 2 * log2(denom)) / (2 * b) - penalty
        results.append(
            {
                "b": b,
                "w": w,
                "full_rate": f"{g:.13f}",
                "band_rate": f"{k:.13f}",
                "band_share": display(F(count, total**2)),
                "excess": f"{k - R:.13f}",
            }
        )
    return results


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    write_csv(ROOT / "johnson_rates.csv", rates())
    write_csv(ROOT / "johnson_lp.csv", solve("--search" in sys.argv))
