"""Fully weight-synchronized H pairs, including between-cohort pairings."""

from first import dp
from core import *
from fractions import Fraction


def exact():
    sig = []
    for line in (BUILD / "ABCDEH.groups").open():
        k, u, n, *weights = map(int, line.split())
        if k != 6:
            continue
        assert n == 2
        sig.append(weights + [u - sum(weights)])
    T = dp()[0, 0, 0, :, :, 0, :]
    E = np.zeros((7, 109, 19))
    mu = var = 0
    mass = np.array([comb(126 - f, 7) for f in range(127)], float)
    for weights in sig:
        prev = np.ones(1)
        for j, w in enumerate(weights):
            p = T[w, w, :]
            E[j, : len(prev)] += np.outer(prev, p)
            prev = np.convolve(prev, p)
        assert np.isclose(prev.sum(), 1)
        mu += prev @ mass
        var += prev @ (mass**2) - (prev @ mass) ** 2
    O = ledger("ABCDEH.counts")["M1k6"]
    assert O[0].sum() == len(sig)
    n = int(O[0].sum())
    a = int(sum(int(z) * comb(126 - i - d, 7) for (i, d), z in np.ndenumerate(O[-1])))
    stat = (a - mu) / np.sqrt(var)
    save(
        "strict_total",
        "pairs exit_mass mean sd standardized bits_per_test model_bits_per_test",
        [[n, a, mu, np.sqrt(var), stat, fullcost(O), fullcost(E)]],
    )
    print(n, stat, fullcost(O), fullcost(E))
    data = []
    curves = []
    for j in range(7):
        assert np.isclose(E[j].sum(), n)
        actual, expected = [Z[j] * ENTER / (Z[j] * ENTER).sum() for Z in (O, E)]
        order = defaultdict(lambda: [0, 0.0, 0.0])
        for f in range(18 * j + 1):
            for d in range(19):
                k = 126 - f
                den = comb(k - d, 7)
                ratio = Fraction(comb(k, 7), den) if den else float("inf")
                item = order[ratio]
                item[0] += int(O[j, f, d])
                item[1] += actual[f, d]
                item[2] += expected[f, d]
        for r, (cnt, v, u) in sorted(order.items()):
            data.append([j + 1, str(r), log2(r), cnt, v, u, v - u])
        curves.append(
            [
                j + 1,
                cost(*single(O[j])),
                cost(*single(E[j])),
                actual[:, :13].sum(),
                expected[:, :13].sum(),
            ]
        )
    save(
        "strict_steps",
        "window ratio loss pairs probability fixed_segment_weights gap",
        data,
    )
    save(
        "strict_windows", "window one_due model_one_due six_plus model_six_plus", curves
    )


if __name__ == "__main__":
    exact()
