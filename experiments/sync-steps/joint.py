"""Full seven-segment references for the same pairs throughout."""

from core import *
from steps import se, write_gz
from fractions import Fraction


def main():
    res = []
    masses = []
    totals = []
    by_due = []
    for rule in [
        "P10",
        "P01",
        "P11",
        "P20",
        "P02",
        "L00",
        "L10",
        "L01",
        "L11",
        "L20",
        "L22",
        "C00",
        "C11",
        "C22",
    ]:
        vals = [
            r
            for r in read(OUT / "boundary_tests.csv")
            if r["sample"] == "within" and r["rule"] == rule
        ]
        assert len(vals) == 154
        for a in range(1, 8):
            v = np.array(
                [
                    [
                        float(r[k])
                        for k in (
                            "bits_per_test",
                            "fixed_local_weights",
                            "boundary_model",
                        )
                    ]
                    for r in vals
                    if int(r["due"]) == a
                ]
            )
            by_due.append(
                [
                    rule,
                    a,
                    len(v),
                    *v.mean(0),
                    v[:, 0].min(),
                    v[:, 0].max(),
                    max(abs(v[:, 0] - v[:, 2])),
                ]
            )
    save(
        "by_due",
        "rule due cells observed fixed_local boundary min max max_abs_gap",
        by_due,
    )
    for tag, samples in [(s, s) for s in "ABCDEF"] + [("within", "ABCDE")]:
        z = sum(
            np.loadtxt(BUILD / (s + ".flow")).reshape((65, 3, 7, 7)) for s in samples
        )
        # Deletions remove all pairs incident to each group of starts.
        x = np.concatenate([z[-1:], z[-1:] - z[:-1]])
        w, e, t, k, h, b, u = x.transpose(3, 0, 1, 2)
        n = round(w[0, 0, 0] / comb(126, 7))
        assert np.allclose(e[:, :, :6], w[:, :, 1:], rtol=1e-10)
        grid = sum(
            np.fromfile(BUILD / (s + ".grid")).reshape((3, 7, 109, 19)) for s in samples
        )
        assert np.allclose(grid.sum((2, 3)), n)
        assert np.allclose((grid * ENTER).sum((2, 3)), w[0], rtol=1e-10)
        assert np.allclose((grid * EXIT).sum((2, 3)), e[0], rtol=1e-10)
        if tag != "F":
            obs = sum(ledger(s + ".path", lambda k: k == "P11")["P11"] for s in samples)
            assert np.array_equal(grid[0], obs)

        def metric(name, win, d):
            delta = d[:, 0] - d[:, 2]
            res.append([tag, n, name, win, *d[0], delta[0], se(delta)])

        for name, v in [
            ("one_due", np.log2(t / k)),
            ("loss", np.log2(w / e)),
            ("six_plus", h / w),
        ]:
            for j in range(7):
                metric(name, j + 1, v[:, :, j])
            metric(name, "mean", v.mean(2))
        metric("terminal_per_test", "all", np.log2(w[:, :, 0] / e[:, :, -1]) / 7)
        metric("band_4.10_4.12", 7, (b / w)[:, :, -1])
        metric("atom_46483_2697", 7, (u / w)[:, :, -1])
        if tag not in ("within", "F"):
            continue
        for j in range(7):
            ratios = defaultdict(lambda: np.zeros(3))
            v = grid[:, j] * ENTER / w[0, :, j, None, None]
            for f in range(18 * j + 1):
                for d in range(19):
                    den = comb(126 - f - d, 7)
                    r = Fraction(comb(126 - f, 7), den) if den else float("inf")
                    ratios[r] += v[:, f, d]
            assert np.allclose(sum(ratios.values()), 1)
            for r, vec in sorted(ratios.items()):
                masses.append([tag, j + 1, str(r), log2(r), *vec, vec[0] - vec[2]])
            a = np.array(list(ratios.values()))
            delta = a[:, 0, None] - a[:, 1:]
            totals.append(
                [
                    tag,
                    j + 1,
                    *(np.abs(delta).sum(0) * 0.5),
                    *np.abs(delta.cumsum(0)).max(0),
                ]
            )
        print(tag, n)
    save(
        "full_path", "sample pairs metric window observed weights residues gap se", res
    )
    save(
        "full_distances",
        "sample window TV_weights TV_residues CDF_weights CDF_residues",
        totals,
    )
    write_gz(
        "full_steps", "sample window ratio loss observed weights residues gap", masses
    )


if __name__ == "__main__":
    main()
