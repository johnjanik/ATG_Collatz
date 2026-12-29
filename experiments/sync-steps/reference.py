"""Full fixed-weight distribution, computed without simulating shuffles."""

from core import *


def C(n, k):
    return 0 if not 0 <= k <= n else comb(n, k)


@cache
def letter_miss(m=126):
    # Given a uniformly located set of D mismatching bits, exactly F letters
    # are hit. There are D-F double hits and 2F-D single hits.
    P = np.array(
        [
            [
                comb(m, i) * C(i, d - i) * (1 << max(2 * i - d, 0)) / comb(2 * m, d)
                for i in range(m + 1)
            ]
            for d in range(2 * m + 1)
        ]
    )
    assert np.max(abs(P.sum(1) - 1)) < 1e-13
    return P


@cache
def bit_miss(u, v, m=126):
    N = 2 * m
    prob = np.zeros(N + 1)
    for i in range(max(u + v - N, 0), min(u, v) + 1):
        prob[u + v - 2 * i] = comb(u, i) * comb(N - u, v - i) / comb(N, v)
    return prob


def weight_mix(values, wt, mode):
    # Counts for each row weight by batch. G compares within each batch,
    # H compares across batches. Delete-one-batch estimates remove a row
    # and every edge touching it, using the same model normalization.
    data = []
    for u, v in combinations_with_replacement(values, 2):
        p, q = wt[:, u], wt[:, v]

        def pairs(a, b):
            return a * (a - 1) // 2 if u == v else a * b

        if mode == "G":
            a = pairs(p, q)
            n = a.sum()
            rem = n - a
        else:
            n = pairs(p.sum(), q.sum())
            rem = pairs(p.sum() - p, q.sum() - q)
        if n:
            data.append((np.r_[n, rem], bit_miss(u, v)))
    weights, pr = zip(*data)
    return np.array(weights).T @ np.array(pr) @ letter_miss()


@cache
def rowmix(s, g):
    wt = np.zeros((64, 253), dtype=np.int64)
    with open("build/" + s + ".txt") as fp:
        for r in fp:
            b, _, _, w, u, _ = r.split(maxsplit=5)
            if g == "G" or int(u) >= 142:
                wt[int(b), int(u)] += 1
    vals = tuple(np.flatnonzero(wt.sum(axis=0)).tolist())
    return weight_mix(vals, wt, g)


@cache
def condition(k):
    # Probability of one SPECIFIED pattern of k hits among 126-r
    # exposed letters, conditional on the final number of hits.
    return np.array(
        [[C(k, f - i) / comb(126, f) for i in range(127 - k)] for f in range(127)]
    )


@cache
def coeff(j):
    return np.outer(
        np.array([C(18 * j, i) for i in range(127)], float),
        [comb(18, i) for i in range(19)],
    )[:109]


def expected(mix):
    x = np.zeros((len(mix), 7, 109, 19))
    for j in range(7):
        r = 108 - 18 * j
        nr = 18 * j + 1
        # pair counts, unweighted
        x[:, j, :nr] = (mix @ condition(r))[:, (F + D)[:nr]] * coeff(j)[None, :nr]
    assert np.allclose(x.sum(axis=(2, 3)), mix.sum(1)[:, None])
    return x


@cache
def twomap(j):
    g = np.arange(18 * j + 1)
    v = np.array([comb(18 * j, i) * comb(126 - i, 7) for i in g], float)
    return (
        condition(90 - 18 * j)[:, g[:, None] + np.arange(37)] * v[None, :, None]
    ).sum(axis=1)


def expected_adj(mix):
    # Entry-weighted mass at adjacent windows for the SAME pair,
    # without imposing letter survival again at the intervening cut.
    x = np.zeros((len(mix), 6, 19, 19))
    c = np.array([comb(18, i) for i in range(19)])
    ij = np.add.outer(np.arange(19), np.arange(19))
    for j in range(6):
        x[:, j] = (mix @ twomap(j))[:, ij] * np.outer(c, c)
    return x


def real(s, g):
    if s in "ABC":
        y = arr()
        for r in read("inputs/" + s + "-transitions.csv"):
            if r["id"][-1] == g:
                y[
                    int(r["window"]) - 1,
                    int(r["earlier_disagreements"]),
                    18 - int(r["current_agreements"]),
                ] += int(r["pairs"])
        if g == "G":
            return y
    a = ledger(s + ".broad", lambda k: k == "all")["all"]
    if s in "ABC":
        assert np.array_equal(a, y)
    return a


def adjacent(s):
    A = np.zeros((6, 19, 19))
    for line in open("build/" + s + ".joint"):
        j, f, d, e, n = map(int, line.split())
        A[j - 1, d, e] += n * comb(126 - f, 7)
    return A
