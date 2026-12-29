"""Exact position-by-position control and conditional consecutive-window tests."""

from first import dp
from core import *
from steps import stat, se


def setup():
    T = dp()
    for a, b in [(0, 1), (1, 0), (1, 1), (2, 0), (0, 2), (2, 2)]:
        with open(f"build/P{a}{b}.ref", "w") as f:
            for p, u, v, r in zip(*np.nonzero(T[a, b].sum(axis=-1))):
                print(
                    u,
                    v,
                    p,
                    r,
                    T[0, 0, 0, u, v, 0, :13].sum(),
                    T[a, b, p, u, v, r, :13].sum(),
                    file=f,
                )


def profile(a, b, p):
    # DP on a single word, tracking weight and trits. Column 0 counts all
    # words, the other 72 count the four possible letters at each position.
    m = 3**b
    tab = np.zeros((37, m, 73), dtype=np.int64)
    tab[0, 0, 0] = 1
    for j in range(18):
        dest = np.zeros_like(tab)
        for z in range(4):
            if j == 0 and z % (2**a) != p:
                continue
            w = z.bit_count()
            for r in range(m):
                q = r
                for i in range(2):
                    q = ((3 * q + 1 if z >> i & 1 else q) * 5) % m
                orig = tab[: 37 - w, r]
                after = dest[w:, q]
                after += orig
                after[:, 1 + 4 * j + z] += orig[:, 0]
        tab = dest
    return tab


def prediction():
    T = dp()
    lookup = {}
    for a, b in [(0, 0), (0, 1), (1, 0), (1, 1), (2, 0), (0, 2), (2, 2)]:
        for p in range(2**a):
            table = profile(a, b, p)
            for r in range(3**b):
                q = table[:, r]
                norms = q[:, 0].copy()
                norms[norms == 0] = 1
                freq = q[:, 1:].reshape((37, 18, 4)) / norms[:, None, None]
                ex = np.einsum("uaj,vaj->uva", freq, freq)
                for u in range(37):
                    for v in range(u, 37):
                        if not q[u, 0] or not q[v, 0]:
                            continue
                        assert np.isclose(
                            ex[u, v].sum(), T[a, b, p, u, v, r] @ np.arange(18, -1, -1)
                        )
                        lookup[(a, b, p, u, v, r)] = ex[u, v]
    return lookup


def analyze():
    lookup = prediction()
    X = {}
    Z = {}
    for s in "ABCDE":
        tab = defaultdict(Counter)
        sums = defaultdict(lambda: np.zeros((4, 18)))
        for line in open("build/" + s + ".conditions"):
            k, t = line.split(" ", 1)
            j, f, u, v, p, r, n = map(int, t.split())
            tab[k, j][u, v, p, r] += n
        for line in open("build/" + s + ".profile"):
            k, t = line.split(" ", 1)
            j, n, *pos = map(int, t.split())
            a, b = map(int, k[1:])
            H = sums[k, j]
            H[0] = n
            H[1] = pos
            assert sum(tab[k, j].values()) == n
            for (u, v, p, r), num in tab[k, j].items():
                H[2] += num * lookup[0, 0, 0, u, v, 0]
                H[3] += num * lookup[a, b, p, u, v, r]
        X[s] = sums
        z = defaultdict(lambda: np.zeros((65, 7, 13)))
        for line in open("build/" + s + ".serie"):
            k, j, i, *data = line.split()
            z[k][int(i), int(j) - 1] = list(map(float, data))
        Z[s] = z
    results = []
    series = []
    for tag, sub in [(s, s) for s in "ABCDE"] + [
        ("old", "ABC"),
        ("fresh", "DE"),
        ("within", "ABCDE"),
    ]:
        keys = set().union(*(Z[s] for s in sub))
        for k in sorted(keys):
            points = []
            for j in range(1, 8):
                A = sum(X[s][k, j] for s in sub)
                points.append(A)
            for j, Q in enumerate(points + [sum(points)]):
                n, o, w, b = Q
                for i in range(18):
                    results.append(
                        [
                            tag,
                            k,
                            j + 1 if j < 7 else "all",
                            i + 1,
                            int(n[i]),
                            o[i] / n[i],
                            w[i] / n[i],
                            b[i] / n[i],
                            (o[i] - b[i]) / n[i],
                        ]
                    )
            agg = sum(Z[s][k] for s in sub)
            d = np.concatenate([agg[-1:], agg[-1:] - agg[:-1]])
            (
                w,
                hit,
                fw,
                bc,
                joint,
                jfw,
                jbc,
                prod,
                post,
                rawprod,
                postraw,
                gap,
                rawgap,
            ) = d.transpose(2, 0, 1)
            assert np.allclose(hit - bc, gap, atol=1e-7 * w.max())
            for j in range(8):
                if j == 7:
                    get = lambda x: x.mean(1)
                else:
                    get = lambda x: x[:, j]
                fields = [
                    get(hit / w)[0],
                    get(fw / w)[0],
                    get(bc / w)[0],
                    get(gap / w)[0],
                    se(get(gap / w)),
                ]
                if j == 6:
                    rest = [""] * 13
                else:
                    if j == 7:
                        get = lambda x: x[:, :6].mean(1)
                    rest = [
                        get(joint / w)[0],
                        get(jfw / w)[0],
                        get(jbc / w)[0],
                        get((joint - jbc) / w)[0],
                        se(get((joint - jbc) / w)),
                        get(joint / hit)[0],
                        get(postraw / hit)[0],
                        get(post / hit)[0],
                        get((joint - post) / hit)[0],
                        se(get((joint - post) / hit)),
                        get(rawprod / w)[0],
                        get(prod / w)[0],
                        se(get(prod / w)),
                    ]
                series.append([tag, k, j + 1 if j < 7 else "mean", *fields, *rest])
    save(
        "positions",
        "sample rule window letter pair_visits observed fixed_local boundary corrected_gap",
        results,
    )
    save(
        "path_recurrence",
        "sample rule window hit fixed_hit boundary_hit hit_gap hit_se both fixed_both boundary_both both_gap both_se next_given_hit fixed_next boundary_next next_gap next_se raw_product centered_product product_se",
        series,
    )


if __name__ == "__main__":
    if "setup" in sys.argv:
        setup()
    else:
        analyze()
