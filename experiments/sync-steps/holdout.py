from core import *
from steps import stat, se


def holdout():
    z = np.zeros((65, 7, 13))
    for line in (BUILD / "F.serie").open():
        key, j, i, *a = line.split()
        assert key == "P11"
        z[int(i), int(j) - 1] = list(map(float, a))
    tot = np.concatenate([z[-1:], z[-1:] - z[:-1]])
    w, hit, fw, bc, joint, jfw, jbc, prod, post, rawprod, postraw, gap, rawgap = (
        tot.transpose(2, 0, 1)
    )
    count = int((BUILD / "F.profile").read_text().split()[2])
    output = []

    def record(name, den, values, other):
        for j in range(values.shape[1]):
            output.append([name, den, j + 1, *stat(values[:, j], other[:, j])])
        output.append([name, den, "mean", *stat(values.mean(1), other.mean(1))])

    record("mod6_product", count, (prod / w)[:, :6], np.zeros((65, 6)))
    record("mod6_next", count, (joint / hit)[:, :6], (post / hit)[:, :6])
    record("mod6_hit", count, hit / w, bc / w)
    z = np.zeros((65, 7, 39))
    for line in (BUILD / "F.residual").open():
        key, j, i, *a = line.split()
        assert key == "P10"
        z[int(i), int(j)] = list(map(float, a))
    tot = np.concatenate([z[-1:], z[-1:] - z[:-1]])
    n = round(z[-1, 0, 0] / comb(126, 7))
    record("mod2_d15", n, tot[:, :, 16] / tot[:, :, 0], tot[:, :, 35] / tot[:, :, 0])
    for row in output:
        if row[2] == "mean":
            print(row)
    save("holdout", "test pairs window observed model gap se", output)


if __name__ == "__main__":
    holdout()
