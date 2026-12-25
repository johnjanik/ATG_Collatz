"""Exact finite histograms and numerical checks of the entropy identity.

The probabilities in each bit table count ordered nine-tuples.  The first
slot contributes one hit and the remaining eight contribute Z(u)**8.
"""

import csv
import sys
from collections import Counter, defaultdict
from math import fsum, log, log2

from check_sieve import viable
from shared_digits import parity

CASES = [(9, 6, 4), (12, 8, 5), (14, 9, 7), (11, 7, 10), (12, 8, 11), (19, 12, 18)]
COLUMNS = [
    "m",
    "k",
    "h",
    "n",
    "words",
    "V",
    "occupied",
    "peak",
    "M",
    "max_positive_far",
    "log_M_N",
    "D_lift",
    "D_high",
    "sum_d_r",
    "sum_d_b",
    "sum_K",
    "sum_I",
    "sum_paid",
    "S",
    "S_far",
    "variance",
]


def entropy(counts):
    mass = sum(counts)
    return fsum(x * log2(mass / x) for x in counts if x) / mass if mass else 0.0


def fibers(m, k, h):
    q, d = 1 << m, 3**k
    n = (d + k * d // 3).bit_length()
    radius = (d + k * d // (3 * q)) >> h
    result = defaultdict(list)
    count = 0
    for t, x, c in viable(m, k):
        count += 1
        w = parity(x, m)
        # At position j the contribution of all earlier ones is prefix[j].
        running = i = 0
        prefix = []
        for j in range(m):
            prefix.append(running)
            if (w >> j) & 1:
                i += 1
                running += (1 << j) * 3 ** (k - i)
        assert running == c
        for v in range(-radius, radius + 1):
            shift = (v * q << h) % d
            u = (c - shift) % (1 << n)
            result[u].append((v, w, shift, prefix))
    assert all(len({v for v, *_ in hits}) == len(hits) for hits in result.values())
    return n, radius, count, result


def run(m, k, h):
    n, radius, count, hits = fibers(m, k, h)
    sigma = k / m
    beta = 2 * sigma - 1
    moment = sum(len(values) ** 9 for values in hits.values())
    size = (2 * radius + 1) * count
    y0 = size / (1 << n)
    threshold = (2 ** (0.001 * m) / y0) ** (1 / 8)

    def floor_cut(scale):
        # Candidate floor of K * 2**n / scale. Certify the two endpoints
        # using K**8000 = 2**(m+1000*n)/size**1000.
        value = int(threshold * (1 << n) / scale)
        factor = scale**8 * size
        rhs = 1 << (m + 9000 * n)
        assert (value**8 * factor) ** 1000 <= rhs < ((value + 1) ** 8 * factor) ** 1000
        return value

    lifts = Counter()
    repeated = Counter()
    variances = {}
    scores = {}
    for u, values in hits.items():
        z = len(values)
        for v, *_ in values:
            lifts[v] += z**8
        variances[u] = sum(
            (sum(2 * ((w >> j) & 1) - 1 for _, w, *_ in values) / z - beta) ** 2
            for j in range(m)
        )
        if z <= 30:
            mean = sum((a[1] ^ b[1]).bit_count() for a in values for b in values) / z**2
            assert abs(variances[u] - 4 * m * sigma * (1 - sigma) + 2 * mean) < 1e-10
        scores[u] = [0.0, 0.0]
    assert sum(lifts.values()) == moment
    loss = log2(2 * radius + 1) - entropy(lifts.values())
    dh = dr = db = kl = info = paid = 0.0
    for j in range(n):
        mask = (1 << j) - 1
        groups = defaultdict(list)
        for u in hits:
            groups[u & mask].append(u)
        gap = floor_cut(m << max(m, j))
        cutoff = floor_cut(1 << j)
        for a, addresses in groups.items():
            by_lift = defaultdict(lambda: [0, 0])
            signs = [[0, 0], [0, 0]]
            raw = Counter()
            num = 0
            for u in addresses:
                bit = (u >> j) & 1
                z = len(hits[u])
                num += z
                for v, w, shift, prefix in hits[u]:
                    raw[v] += 1 - 2 * bit
                    by_lift[v][bit] += z**8
                    if j < m:
                        bit_w = (w >> j) & 1
                        numerator = a + shift - prefix[j]
                        assert numerator % (1 << j) == 0
                        assert ((numerator >> j) & 1) == (bit ^ bit_w)
                        signs[bit][bit_w] += z**8
            delta = sum(raw.values())
            high = num > cutoff
            if high:
                near = sum(
                    weight * raw.get(v + t, 0)
                    for v, weight in raw.items()
                    for t in range(-gap, gap + 1)
                )
                far = max(0, delta**2 - near) / num**2
                assert abs(far - (delta / num) ** 2) <= 2 / m + 1 / threshold + 1e-12
            else:
                far = 0
            for u in addresses:
                scores[u][0] += (delta / num) ** 2
                scores[u][1] += far
                if far:
                    repeated[u] += 1
            totals = [sum(row[i] for row in by_lift.values()) for i in (0, 1)]
            mass = sum(totals)
            prob = mass / moment
            if j >= m:
                dh += prob * (1 - entropy(totals))
                continue
            assert [sum(row) for row in signs] == totals
            minus, plus = ([signs[0][v], signs[1][1 - v]] for v in (0, 1))
            hb = entropy(totals)
            hr = entropy([sum(minus), sum(plus)])
            ht = sum(entropy(row) * sum(row) for row in signs) / mass
            cross = (
                -sum(
                    sum(row[i] for row in signs) * log2(t)
                    for i, t in enumerate([1 - sigma, sigma])
                )
                / mass
            )
            hb_c = sum(entropy(row) * sum(row) for row in [minus, plus]) / mass
            hb_v = fsum(entropy(row) * sum(row) for row in by_lift.values()) / mass
            assert abs(hb_c - ht - hb + hr) < 1e-11
            assert min(cross - ht, hb_c - hb_v) > -1e-11
            dr += prob * (1 - hr)
            db += prob * (1 - hb)
            kl += prob * (cross - ht)
            info += prob * (hb_c - hb_v)
            if 9 * (1 - hr) - (1 - hb) - 9 * (cross - ht + hb_c - hb_v) > 1e-11:
                paid += prob
    s, sfar = (
        fsum(len(hits[u]) ** 9 * score[i] for u, score in scores.items()) / moment
        for i in (0, 1)
    )
    var = fsum(len(hits[u]) ** 9 * x for u, x in variances.items()) / moment
    b0 = log2(2 * radius + 1) + m * entropy([k, m - k]) - n
    rate = log2(moment) - n
    assert (
        abs(rate - (9 * b0 - 9 * loss + 8 * dh + 9 * dr - db - 9 * kl - 9 * info))
        < 1e-8
    )
    if 1 / log2(3) <= sigma <= 0.636:
        g = 1 / (2 * log(2))
        for z in (0, 1 / 8, 1 / 5):
            c = 81 * g * beta**2 / (1 - z - 9 * beta**2)
            weighted = fsum(
                len(hits[u]) ** (9 + z / 2)
                * 2 ** (g * z / 4 * scores[u][0] - c * variances[u])
                for u in hits
            )
            assert (
                log2(weighted) - n
                <= 9 * b0 + z / 2 * log2(y0) + (8 + z) * (n - m) + 1e-10
            )
    return [
        m,
        k,
        h,
        n,
        count,
        radius,
        len(hits),
        max(map(len, hits.values())),
        moment,
        max(repeated.values(), default=0),
        *(f"{x:.8f}" for x in [rate, loss, dh, dr, db, kl, info, paid, s, sfar, var]),
    ]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(COLUMNS)
    for case in CASES:
        writer.writerow(run(*case))
        sys.stdout.flush()
