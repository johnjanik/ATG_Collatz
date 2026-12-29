from core import *
from steps import stat


def main():
    X = {}
    for s in "ABCDE":
        D = defaultdict(lambda: np.zeros((65, 7, 39)))
        for line in (BUILD / (s + ".residual")).open():
            k, j, i, *z = line.split()
            D[k][int(i), int(j)] = list(map(float, z))
        X[s] = D
    checks = {
        (r["rule"], int(r["window"]) - 1, int(r["d"])): r
        for r in read("results/boundary_misses.csv")
    }
    rows = []
    for tag, sub in [(s, s) for s in X] + [
        ("old", "ABC"),
        ("fresh", "DE"),
        ("within", "ABCDE"),
    ]:
        for k in sorted(X["A"]):
            z = sum(X[s][k] for s in sub)
            v = np.concatenate([z[-1:], z[-1:] - z[:-1]])
            a = v[:, :, 1:20] / v[:, :, [0]]
            b = v[:, :, 20:] / v[:, :, [0]]
            assert np.max(abs(b.sum(2) - 1)) < 1e-8
            for d in range(19):
                if tag == "within":
                    for j in range(7):
                        t = checks.get((k, j, d))
                        if t:
                            assert abs(float(t["boundary"]) - b[0, j, d]) < 1e-8
                rows.append(
                    [
                        tag,
                        k,
                        d,
                        *stat(a[:, :, d].mean(1), b[:, :, d].mean(1)),
                        int(sum(a[0, :, d] > b[0, :, d])),
                    ]
                )
    save(
        "corrected_misses",
        "sample rule d observed boundary gap se positive_windows",
        rows,
    )


if __name__ == "__main__":
    main()
