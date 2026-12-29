"""Step masses and same-pair repetition. Refit the fixed-weight reference
after every batch deletion. All percentages stored as fractions."""

from reference import *
from fractions import Fraction
import gzip


def panel(s, g):
    actual = real(s, g)
    mx = rowmix(s, g)
    isH = g == "H"
    if not isH:
        return actual[None], expected(mx[:1]), None, None
    removed = np.fromfile(BUILD / (s + ".inc"), dtype=np.uint32).reshape(64, 7, 109, 19)
    y = np.concatenate([actual[None], actual - removed])
    assert (y >= 0).all() and np.allclose(y.sum(axis=(2, 3)), mx.sum(axis=1)[:, None])
    joint = adjacent(s)
    dif = np.fromfile(BUILD / (s + ".adj"), dtype=np.uint64).reshape(64, 6, 19, 19)
    z = np.concatenate([joint[None], joint - dif])
    pr = expected(mx)
    pj = expected_adj(mx)
    for r, q in [(y, z), (pr, pj)]:
        assert np.allclose(
            (r[:, :6] * ENTER).sum(axis=2), q.sum(axis=3), rtol=1e-10, atol=0.05
        )
    return y, pr, z, pj


def norm(u):
    return u / u.sum(axis=(-2, -1), keepdims=True)


def se(d):
    if len(d) == 1:
        return np.full_like(np.asarray(d[0], float), np.nan)
    return np.sqrt(63 * np.var(d[1:], axis=0))


def stat(a, b):
    return [a[0], b[0], a[0] - b[0], se(a - b) if len(a) > 1 else ""]


def one_due(y):
    projected = B[6, 108 - np.arange(109)] @ y
    return -np.log2((projected @ (18 - np.arange(19))) / (18 * projected.sum(axis=-1)))


def write_gz(name, head, rows):
    with gzip.open(OUT / (name + ".csv.gz"), "wt", newline="") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow(head.split())
        w.writerows(rows)


def summaries(tag, g, oo, mm, joint, pjoint):
    O = norm(oo * ENTER)
    P = norm(mm * ENTER)
    costs = one_due(oo)
    model = one_due(mm)

    def win(z):
        return -np.log2((z * EXIT).sum(axis=(-2, -1)) / (z * ENTER).sum(axis=(-2, -1)))

    wc, wm = win(oo), win(mm)
    totals.append(
        [
            tag,
            g,
            int(oo[0, 0].sum()),
            *stat(wc.sum(axis=1) / 7, wm.sum(axis=1) / 7),
            *stat(costs.mean(1), model.mean(1)),
        ]
    )
    dm, pm = O.sum(axis=-2), P.sum(axis=-2)
    for j in range(7):
        idx = defaultdict(list)
        for f in range(18 * j + 1):
            for d in range(19):
                a, b = comb(126 - f, 7), comb(126 - f - d, 7)
                t = Fraction(a, b) if b else float("inf")
                idx[t].append((f, d))
        ordered = sorted(idx)
        # Sum all cells with identical rational survival ratios BEFORE logs.
        asg = np.zeros((109, 19), dtype=int)
        for u, t in enumerate(ordered):
            for f, d in idx[t]:
                asg[f, d] = u

        def merge(v):
            return np.array(
                [
                    np.bincount(asg.ravel(), weights=r.ravel(), minlength=len(idx))
                    for r in v
                ]
            )

        a, b = merge(O[:, j]), merge(P[:, j])
        raw = merge(oo[0:1, j])[0]
        delta = a - b
        gap = np.cumsum(delta[0])
        err = se(delta)
        assert abs(gap[-1]) < 1e-11
        for i, t in enumerate(ordered):
            fs = idx[t]
            atoms.append(
                [
                    tag,
                    g,
                    j + 1,
                    str(t),
                    log2(t),
                    len(fs),
                    int(raw[i]),
                    a[0, i],
                    b[0, i],
                    delta[0, i],
                    err[i] if g == "H" else "",
                    gap[i],
                ]
            )
        if tag in ["within", "fresh", "old"]:
            for t in ordered:
                for f, d in idx[t]:
                    cells.append(
                        [
                            tag,
                            g,
                            j + 1,
                            126 - f,
                            d,
                            str(t),
                            int(oo[0, j, f, d]),
                            O[0, j, f, d],
                            P[0, j, f, d],
                        ]
                    )
        high = dm[:, j, :13].sum(-1)
        pred = pm[:, j, :13].sum(-1)
        desc.append(
            [
                tag,
                g,
                j + 1,
                int(oo[0, j].sum()),
                *stat(costs[:, j], model[:, j]),
                *stat(wc[:, j], wm[:, j]),
                np.max(abs(gap)),
                np.abs(delta[0]).sum() / 2,
                *stat(high, pred),
            ]
        )
        for d in range(19):
            marg.append([tag, g, j + 1, d, *stat(dm[:, j, d], pm[:, j, d])])
        if g == "H":
            sigs[tag, j] = dict(keys=ordered, delta=delta[0], model=b[0], err=err)
        if j == 6:
            for title, mask in [
                (
                    "3.96-4.02",
                    (np.log2(ENTER / np.maximum(1, EXIT)) >= 3.96)
                    & (np.log2(ENTER / np.maximum(1, EXIT)) <= 4.02),
                ),
                (
                    "4.10-4.12",
                    (np.log2(ENTER / np.maximum(1, EXIT)) >= 4.10)
                    & (np.log2(ENTER / np.maximum(1, EXIT)) <= 4.12),
                ),
                ("K-3d=4", K - 3 * D == 4),
                ("K-3d=3", K - 3 * D == 3),
            ]:
                bands.append(
                    [tag, g, title, *stat(O[:, j, mask].sum(1), P[:, j, mask].sum(1))]
                )
    for d in range(19):
        u, v = dm[:, :, d], pm[:, :, d]
        jointd.append(
            [tag, g, d, *stat(u.mean(1), v.mean(1)), int((u[0] > v[0]).sum())]
        )
    if g != "H":
        return
    U, V = norm(joint), norm(pjoint)
    assert np.allclose(U.sum(-1), dm[:, :6])
    assert np.allclose(V.sum(-1), pm[:, :6])
    for j in range(6):
        u = U[:, j]
        v = V[:, j]
        e = se(u - v)
        for d in range(19):
            for h in range(19):
                jcells.append(
                    [
                        tag,
                        j + 1,
                        d,
                        h,
                        u[0, d, h],
                        v[0, d, h],
                        u[0, d, h] - v[0, d, h],
                        e[d, h],
                    ]
                )
    # High agreements, at least six letters. Follow the same pair at
    # entry, with the same original seven-set allocation.
    for lim in (10, 11, 12, 13, 14):
        a, b = [x[:, :, : lim + 1, : lim + 1].sum((-2, -1)) for x in (U, V)]
        c, d = [x[:, :, : lim + 1].sum((-2, -1)) for x in (U, V)]
        for j in range(6):
            repeats.append(
                [
                    tag,
                    j + 1,
                    lim,
                    *stat(a[:, j], b[:, j]),
                    *stat((a / c)[:, j], (b / d)[:, j]),
                ]
            )
        repeats.append(
            [
                tag,
                "mean",
                lim,
                *stat(a.mean(1), b.mean(1)),
                *stat((a / c).mean(1), (b / d).mean(1)),
            ]
        )


def analysis():
    for g, tags in [("G", "ABC"), ("H", "ABCDE")]:
        agg = None
        fresh = None

        def plus(y, z):
            if y is None:
                return [x.copy() if x is not None else None for x in z]
            for i, item in enumerate(z):
                if item is not None:
                    y[i] += item
            return y

        for s in tags:
            data = panel(s, g)
            summaries(s, g, *data)
            agg = plus(agg, data)
            if s == "C" and g == "H":
                summaries("old", g, *agg)
            if s in "DE":
                fresh = plus(fresh, data)
            print("Finished", s, g, flush=True)
        if g == "H":
            summaries("fresh", g, *fresh)
        summaries("within", g, *agg)
    tests = []
    for j in range(7):
        r = sigs["old", j]
        k = max(
            (i for i, p in enumerate(r["model"]) if p >= 0.001),
            key=lambda i: abs(r["delta"][i] / r["err"][i]),
        )
        ratios = r["keys"]
        for s in ("old", "D", "E", "fresh"):
            a = sigs[s, j]
            assert a["keys"] == ratios
            tests.append(
                [
                    s,
                    j + 1,
                    str(ratios[k]),
                    log2(ratios[k]),
                    a["model"][k],
                    a["delta"][k],
                    a["err"][k],
                    a["delta"][k] / a["err"][k],
                ]
            )
    save(
        "held_out",
        "sample window ratio loss expected difference difference_se standardized",
        tests,
    )
    write_gz(
        "loss_steps",
        "sample population window ratio loss number_of_cells pairs observed fixed_total difference difference_se cdf_difference",
        atoms,
    )
    write_gz(
        "step_cells",
        "sample population window K d ratio pairs observed fixed_total",
        cells,
    )
    save(
        "population",
        "sample population pairs total_per_test model_total_per_test gap_total se_total mean_one_due model_one_due gap_one se_one",
        totals,
    )
    save(
        "windows",
        "sample population window pairs one_due fixed_one gap_one se_one loss fixed_loss gap_loss se_loss max_cdf_gap TV six_plus fixed_six_plus gap_six_plus se_six_plus",
        desc,
    )
    save(
        "misses", "sample population window d probability expected difference se", marg
    )
    save(
        "misses_mean",
        "sample population d probability expected difference se positive_windows",
        jointd,
    )
    save(
        "near_four", "sample population band probability expected difference se", bands
    )
    save(
        "successive",
        "sample first_window d1 d2 probability expected difference se",
        jcells,
    )
    save(
        "recurrence",
        "sample first_window max_d both expected_both gap_both se_both conditional expected_conditional gap_conditional se_conditional",
        repeats,
    )


if __name__ == "__main__":
    atoms = []
    cells = []
    totals = []
    desc = []
    marg = []
    jointd = []
    bands = []
    jcells = []
    repeats = []
    sigs = {}
    analysis()
