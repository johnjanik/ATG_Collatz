"""Global synchronization and local conditional comparisons."""

from core import *


def dp():
    T = np.zeros((3, 3, 4, 37, 37, 9, 19), dtype=float)
    with (BUILD / "boundary.txt").open() as fp:
        for line in fp:
            a, b, p, w, v, r, *q = map(int, line.split())
            den = sum(q)
            if w == v:
                from math import isqrt

                assert isqrt(den) ** 2 == den
            T[a, b, p, w, v, r] = np.array(q, dtype=float) / den
    return T


def predict(T, filename, which):
    # Aggregate by the actual earlier disagreement count. Preserve each
    # current weight and optionally the measured residue classes.
    fixed = defaultdict(lambda: arr().astype(float))
    cond = defaultdict(lambda: arr().astype(float))
    for line in open("build/" + filename):
        label, rest = line.split(" ", 1)
        if label not in which:
            continue
        a, b = map(int, label[1:])
        if label.startswith("P"):
            j, f, u, v, p, r, n = map(int, rest.split())
        else:
            j, f, u, p, r, n = map(int, rest.split())
            v = u
        assert u >= b
        fixed[label][j - 1, f] += n * T[0, 0, 0, u, v, 0]
        cond[label][j - 1, f] += n * T[a, b, p, u, v, r]
    return fixed, cond


def globalsync(tags):
    groups = [(s, g) for s in tags for g in ("GH" if s in "ABC" else "H")]
    for pool, g in [("ABC", "G"), ("ABCDE", "H")]:
        if set(pool) <= set(tags):
            groups.append((pool, g))
    obs = {}
    stats = {}
    rows = []
    costs = []
    splits = []
    for s, g in groups:
        f = s + g
        obs[s, g] = ledger(f + ".counts", lambda k: k[0] not in "LC")
        stats[s, g] = combined_weight(BUILD / (f + ".groups"))
    for label, gs in [("old", "ABC"), ("fresh", "DE"), ("within", "ABCDE")]:
        if not set(gs) <= set(tags):
            continue
        for g in "GH" if label == "old" else "H":
            obs[label, g] = join([obs[s, g] for s in gs])
            stats[label, g] = tuple(
                sum((stats[s, g][i] for s in gs), Counter()) for i in range(2)
            )
    for (s, g), cases in obs.items():
        N, ref = stats[s, g]
        for k, n in N.items():
            assert cases["M1k" + str(k)][0].sum() == n
        for key, h in sorted(cases.items()):
            n = int(h[0].sum())
            assert (h.sum(axis=(1, 2)) == n).all()
            if not n:
                continue
            expected = ""
            if key.startswith("M1k"):
                k = int(key.split("k")[1])
                expected = cost(n * comb(126, 7), ref[k], 7)
            v = fullcost(h)
            rows.append(
                [
                    s,
                    g,
                    key,
                    n,
                    v,
                    expected,
                    v - expected if v != "" and expected != "" else "",
                ]
            )
            for j, a in enumerate(h):
                x, z = single(a)
                costs.append(
                    [
                        s,
                        g,
                        key,
                        j + 1,
                        n,
                        cost(x, z),
                        cost((a * ENTER).sum(), (a * EXIT).sum()),
                    ]
                )
                for q, r, entry, ex in tests(a, j):
                    splits.append(
                        [s, g, key, j + 1, q, r, entry, ex, cost(entry, ex, r)]
                    )
    save(
        "nested",
        "sample population rule pairs final_bits_per_test segmented_weight_reference observed_minus_reference",
        rows,
    )
    save(
        "nested_windows",
        "sample population rule window pairs cost_one_due aggregate_window_cost",
        costs,
    )
    save(
        "nested_tests",
        "sample population rule window past due entry_before_future exit_before_future bits_per_test",
        splits,
    )


def local(tags):
    T = dp()
    outer = {}
    summ = []
    detail = []
    splits = []
    measures = []
    for s in tags:
        obs = ledger(s + "H.counts", lambda k: k[0] in "LC")
        obs.update(ledger(s + ".path"))
        fixed, cond = predict(T, s + "H.meta", obs)
        a, b = predict(T, s + ".conditions", obs)
        fixed.update(a)
        cond.update(b)
        for k in obs:
            if not np.allclose(obs[k].sum(axis=2), cond[k].sum(axis=2), rtol=1e-11):
                raise ValueError((s, k))
        outer[s] = {k: np.array([obs[k], fixed[k], cond[k]]) for k in obs}
        print("Conditioned", s, flush=True)
    for key, sub in [("old", "ABC"), ("fresh", "DE"), ("within", "ABCDE")]:
        if not set(sub) <= set(tags):
            continue
        D1 = defaultdict(lambda: np.zeros((3, 7, 109, 19)))
        for s in sub:
            for k, h in outer[s].items():
                D1[k] += h
        outer[key] = D1
    for s, groups in outer.items():
        for k, arrays in sorted(groups.items()):
            e = np.array([[single(h) for h in X] for X in arrays])
            if e.min() <= 0:
                continue
            # Each window receives one vote, recombining masks before taking logs.
            c = -np.log2(e[:, :, 1] / e[:, :, 0])
            count = arrays[0].sum(axis=(1, 2)).astype(int)
            summ.append(
                [
                    s,
                    k,
                    count.min(),
                    count.max(),
                    *c.mean(axis=1),
                    c[0].min(),
                    c[0].max(),
                    max(abs(c[0] - c[2])),
                ]
            )
            for j in range(7):
                costs = [
                    cost((X[j] * ENTER).sum(), (X[j] * EXIT).sum()) for X in arrays
                ]
                detail.append(
                    [s, k, j + 1, count[j], *c[:, j], c[0, j] - c[2, j], *costs]
                )
                for jobs in zip(*(tests(X[j], j) for X in arrays)):
                    q, a = jobs[0][:2]
                    splits.append(
                        [s, k, j + 1, q, a, *[cost(x, y, a) for _, _, x, y in jobs]]
                    )
                if s in ("within", "fresh", "old"):
                    gen = arrays[:, j]
                    rates = gen * ENTER[None, :, :]
                    rates /= rates.sum(axis=(1, 2))[:, None, None]
                    for f, d in zip(*np.where(rates.sum(axis=0) > 0)):
                        measures.append(
                            [
                                s,
                                k,
                                j + 1,
                                126 - f,
                                d,
                                int(gen[0, f, d]),
                                *rates[:, f, d],
                            ]
                        )
    save(
        "boundary_summary",
        "sample rule min_pairs max_pairs mean_one_due fixed_local_weights boundary_model min_one_due max_one_due max_abs_corrected_gap",
        summ,
    )
    save(
        "boundary_windows",
        "sample rule window pairs one_due fixed_local_weights boundary_model gap aggregate_loss aggregate_fixed aggregate_boundary",
        detail,
    )
    save(
        "boundary_tests",
        "sample rule window past due bits_per_test fixed_local_weights boundary_model",
        splits,
    )
    save(
        "boundary_atoms",
        "sample rule window K d pairs probability fixed_local_weights boundary_model",
        measures,
    )


if __name__ == "__main__":
    tags = sys.argv[1] if len(sys.argv) > 1 else "ABCDE"
    globalsync(tags)
    local(tags)
