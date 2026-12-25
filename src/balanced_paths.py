"""Forward sign weighting on a fixed address, restarted at any low prefix.

All legal-completion counts, quotient signs and terminal tests are integer.
The logged scores are numerical diagnostics, in natural units internally.
"""

import csv
import sys
from functools import cache
from math import atanh, cosh, exp, fsum, log, tanh

from lift_cycles import minimum_weight

RHO = 1 / 5
POWER = 9 - RHO
LN2 = log(2)


class Path:
    def __init__(self, m, k, h, u, profile=False):
        self.m, self.k, self.h, self.u = m, k, h, u
        d = 3**k
        self.n = (d + k * d // 3).bit_length()
        self.radius = (d + k * d // (3 << m)) >> h
        self.sigma = k / m
        self.beta = 2 * k / m - 1
        cuts = {}
        if profile:
            length = 0
            j = self.radius.bit_length() - 1
            assert j > 0
            while length < h:
                length = min(h, j + (3 ** minimum_weight(length) - 1).bit_length())
                cuts[length] = minimum_weight(length)

        @cache
        def ways(j, w):
            if w > k or w + m - j < k or 3**w < 1 << j or cuts.get(j, w) != w:
                return 0
            if j == m:
                return 1
            return ways(j + 1, w) + ways(j + 1, w + 1)

        self.ways = ways
        self.words = ways(0, 0)
        self.ys = []
        self.p = []
        self.signs = []
        self.rows = []
        # Each state records the current quotient and prefix weight.
        alive = {
            v: ((v << (m + h)) % d, 0) for v in range(-self.radius, self.radius + 1)
        }
        for j in range(m + 1):
            rows = {v: (ways(j, w), w) for v, (_, w) in alive.items()}
            self.rows.append(rows)
            mass = sum(a for a, _ in rows.values())
            self.ys.append(mass * 2 ** (j - self.n))
            if j == m:
                break
            bit = (u >> j) & 1
            signs = {}
            diff = 0
            new = {}
            for v, (z, w) in alive.items():
                c = 2 * (z % 2) - 1
                signs[v] = c
                diff += c * (ways(j + 1, w + 1) - ways(j + 1, w))
                one = (z + bit) % 2
                if ways(j + 1, w + one):
                    term = 3 ** (k - w - 1) if one else 0
                    new[v] = ((z + bit - term) // 2, w + one)
            self.p.append(diff / mass)
            self.signs.append(signs)
            alive = new
        self.high_parts = {v: (-z) % (1 << (self.n - m)) for v, (z, _) in alive.items()}
        self.hits = [v for v, y in self.high_parts.items() if y == u >> m]
        assert self.hits
        for j, p in enumerate(self.p):
            assert abs(self.ys[j + 1] / self.ys[j] - 1 - self.bit(j) * p) < 1e-12

    def bit(self, j):
        return 1 - 2 * ((self.u >> j) & 1)

    def high_penalty(self, mass):
        # At each exposed high bit, compare the two conditional laws
        # on exactly the same remaining lifts.
        total = fsum(mass.values())
        penalty = -(1 - RHO) * log(total)
        live = list(mass)
        for j in range(self.n - self.m):
            left = [v for v in live if not (self.high_parts[v] >> j) & 1]
            p = len(left) / len(live)
            w = fsum(mass[v] for v in left) / total
            affinity = p**RHO * w ** (1 - RHO) + (1 - p) ** RHO * (1 - w) ** (1 - RHO)
            penalty -= log(affinity)
            if self.bit(self.m + j) == 1:
                live = left
            else:
                live = [v for v in live if (self.high_parts[v] >> j) & 1]
            total = fsum(mass[v] for v in live)
        assert live == self.hits and penalty >= -1e-10
        return max(0.0, penalty)

    def balance(self, s):
        m, k, beta = self.m, self.k, self.beta
        counts = self.rows[s]
        size = sum(a for a, _ in counts.values())
        mass = {v: a / size for v, (a, _) in counts.items()}
        jcost = energy = mismatch = 0.0
        log_reference = log(self.ys[s] / self.ys[0])
        align = {v: 0.0 for v in self.hits}
        trace = []
        for j in range(s, m):
            signs = self.signs[j]
            r = fsum(signs[v] * x for v, x in mass.items()) / fsum(mass.values())
            t = max(-beta, min(beta, r))
            lam = atanh(t)
            p, b = self.p[j], self.bit(j)

            def weight(e, p=p, lam=lam):
                return (1 + e * p) ** RHO * (exp(e * beta * lam) / cosh(lam)) ** POWER

            cost = -log((weight(1) + weight(-1)) / 2)
            log_reference += log(weight(b)) + cost
            energy += lam * lam
            mismatch += (p - tanh(11 * beta * lam)) ** 2
            if beta <= 0.272:
                assert (
                    cost + 1e-12
                    >= 0.76 * lam**2 + 0.08 * (p - tanh(11 * beta * lam)) ** 2
                )
                assert cost + 1e-12 >= 0.38 * lam**2 + 0.027 * p**2
            jcost += cost
            before = fsum(mass.values())
            mass = {
                v: mass[v] * (1 + beta * signs[v] * b) / (1 + t * signs[v])
                for v in self.rows[j + 1]
            }
            assert fsum(mass.values()) <= before + 1e-12
            for v in self.hits:
                align[v] += lam * (signs[v] - beta * b)
            trace.append((j, p, r, t, lam, b, cost, fsum(mass.values())))
        z = len(self.hits)
        omega = fsum(mass[v] for v in self.hits)
        p_high = z / len(mass)
        high = (self.n - m) * LN2 + log(omega)
        log_reference += (self.n - m) * LN2 + RHO * log(p_high) + (1 - RHO) * log(omega)
        scores = {}
        for v, a in align.items():
            n, w = counts[v]
            delta = (
                -log(n)
                - (k - w) * log(self.sigma)
                - (m - s - k + w) * log(1 - self.sigma)
            )
            score = (
                log(self.ys[0])
                + 8 * log(self.ys[s])
                + 8 * high
                + POWER * (delta + a)
                - jcost
            )
            adj = score + POWER * log(z * mass[v] / omega)
            assert abs(9 * log(z) - log_reference - adj) < 1e-8
            scores[v] = score
        return (
            scores,
            align,
            trace,
            log_reference,
            high,
            jcost,
            energy,
            mismatch,
            self.high_penalty(mass),
        )


def origin(m, k):
    # A legal path lying at the lowest height at every cut.
    return sum(
        (1 << j) * 3 ** (k - minimum_weight(j + 1))
        for j in range(m)
        if minimum_weight(j + 1) > minimum_weight(j)
    )


def rows(cases):
    for m, k, h, u, profile in cases:
        path = Path(m, k, h, u, profile)
        best = {v: (float("inf"), None) for v in path.hits}
        normalized = best.copy()
        for s in range(m + 1):
            scores, x, _trace, ref, high, cost, energy, gap, penalty = path.balance(s)
            if not s:
                gamma = penalty
                initial = scores
                mx = x
                common = [ref, high, cost, energy, gap, sum(p**2 for p in path.p)]
            for v, value in scores.items():
                best[v] = min(best[v], (value, s))
                normalized[v] = min(normalized[v], (value - penalty, s))
        for v in path.hits:
            yield [
                m,
                k,
                h,
                u,
                int(profile),
                path.words,
                path.radius,
                len(path.rows[m]),
                len(path.hits),
                v,
                best[v][1],
                normalized[v][1],
                *(
                    f"{x:.8f}"
                    for x in [
                        *common,
                        mx[v],
                        initial[v],
                        best[v][0],
                        gamma,
                        initial[v] - gamma,
                        normalized[v][0],
                    ]
                ),
            ]


HEADER = [
    "m",
    "k",
    "h",
    "u",
    "profile",
    "words",
    "V",
    "low_hits",
    "Z",
    "lift",
    "best_start",
    "normalized_start",
    "ln_reference",
    "high",
    "cost",
    "energy",
    "mismatch",
    "sum_p2",
    "alignment",
    "initial_score",
    "min_score",
    "penalty",
    "normalized_initial",
    "normalized_min",
]

CASES = [
    (12, 8, 5, 6497, False),
    (19, 12, 10, 569459, False),
    (41, 26, 31, 4204387439860, False),
    *(
        (m, k, h, origin(m, k), flag)
        for m, k, h in [
            (19, 12, 18),
            (30, 19, 28),
            (41, 26, 38),
            (85, 54, 80),
            (140, 89, 132),
            (190, 120, 180),
        ]
        for flag in (False, True)
    ),
]

if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows(CASES))
