"""Audit phase-1.53 table provenance, observables, stationarity and reflection."""
from pathlib import Path
import json
import sys
import numpy as np
from numpy.linalg import norm

from detuned import read, ROOT, NAMES, weight
from folded import pack

TAGS = {128: "p153c_L128_P0_rand1540", 256: "p153c_L256_P1_rand1561"}
PT = np.array([1, 1, 1, 1, 1, 1, 1, -1, -1])


def check_overlap(vals, means, indices, weights):
    # Z2 conventions b=(X+iY)/2, P2=b_j b_{j+2}, R2=b_j b^dagger_{j+2}.
    j = np.asarray(indices)
    P, R = means[j-1, 0], means[j-1, 2]
    middle = np.stack([means[j, 3], -2*R.imag, 2*P.real, 2*P.imag], axis=1)
    errors = [np.max(abs(middle-vals["mean"][:, [2, 5, 6, 7]]))]
    for side, w in zip(("left", "right"), (weights, weights[:, ::-1])):
        x = np.flatnonzero(np.any(w, axis=0))
        outer = np.stack([means[x, 3]-.5, -2*means[x-1, 2].imag], axis=1)
        est = w[:, x]@outer
        errors.append(np.max(abs(est-vals[side].reshape(len(w), 4)[:, [0, 3]])))
    return max(errors)


def repeat(vals):
    errors = []
    for key in ("mean", "centre_left", "centre_right", "vertex"):
        y = vals[key]
        errors.append(np.max(abs((y[:-1, 0]+y[:-1, -1]/2)-(y[1:, 0]-y[1:, -1]/2))))
    return max(errors)


def reflection(vals):
    print("outer PT mean abs", f"{np.max(abs(vals['left']-vals['right'])):.6g}",
          "cov rel", f"{norm(vals['corr']-vals['corr'].T)/norm(vals['corr']):.6g}")
    for i, name in enumerate(NAMES):
        t = vals["vertex"][:, i]
        r = t-PT[i]*t[::-1].transpose(0, 2, 1)
        m = vals["mean"][:, i]
        print(name, f"mean max {max(abs(m)):.7g}",
              f"PT abs {max(abs(m-PT[i]*m[::-1])):.6g}",
              f"vertex max {np.max(abs(t)):.7g} PT rel {norm(r)/norm(t):.6g}")


def archived(L, folder="."):
    meta, vals = read(Path(folder)/TAGS[L])
    assert meta["tag"] == TAGS[L] and tuple(meta["middle"]) == NAMES
    assert tuple(meta["probes"]) == NAMES[2:6]
    return L, pack(L, meta["centres"], vals)


def report(L, folder="."):
    tag = TAGS[L]
    meta, vals = read(Path(folder)/tag)
    with np.load(ROOT/"qubit_pair_matrix_20261219"/"data"/(tag+".npz")) as old:
        info = json.loads(str(old["extra"]))
        for key in ("run", "source_sha256", "record_sha256", "tag"):
            assert info[key] == meta[key]
        assert info["probes"] == ["P2", "P3", "R2", "n", "b"]
        xs, w, W = weight(L)
        assert meta["anchors"] == xs.tolist() and w == meta["width"]
        ix = meta["centres"]
        assert ix == list(range(ix[0], L-ix[0]))
        error = check_overlap(vals, old["means"], ix, W)
        print(tag, "source, run and record match, chi", info["stage"]["chi"])
    delta = repeat(vals)
    print("Schmidt", meta["entropy_err"], "internal", meta["internal_err"])
    print("archive overlap", f"{error:.5g}", "energy repeat", f"{delta:.5g}")
    assert max(error, delta, meta["entropy_err"], meta["internal_err"]) < 1.e-9
    reflection(vals)
    _, rows = archived(L, folder)
    squared = 0.
    for name, row in zip(("C", "H", "F"), rows):
        z = row.reshape(-1, 3, 3, 4, 4)
        pt = z[::-1].transpose(0, 2, 1, 4, 3)
        distance = norm(z-pt)/(2*norm(z))
        squared += distance**2
        print("scaled", name, "norm", f"{norm(row):.7g}", "max", f"{np.max(abs(row)):.7g}",
              "PT floor", f"{distance:.8g}")
    print("joint PT floor", f"{np.sqrt(squared/3):.8g}")


def synthetic():
    from detuned import triple, Z
    from measure import matrix
    from speeds import window
    for L in TAGS:
        _, width, W = weight(L)
        start = np.flatnonzero(np.any(W, axis=0))[-1]+3
        j = np.arange(start, L-start)
        v = np.random.default_rng(9900+L).normal(size=(len(j), 2, 12, 12))
        corr = np.eye(12)
        _, H, F = pack(L, j, dict(vertex=v, corr=corr))
        direct = []
        for y in L//2+np.arange(-1, 2)*(L//32):
            x, w = window(y, width)
            mid = (v[x-j[0]]+v[x-j[0]-1])/2
            direct.append(np.einsum("i,ipab->pab", w, mid))
        direct = np.asarray(direct).reshape(3, 2, 3, 4, 3, 4)
        direct = direct.transpose(1, 0, 2, 4, 3, 5).reshape(2, 27, 4, 4)
        np.testing.assert_allclose(np.array([H, F])/(2*np.pi*L**4), direct, atol=1.e-14)
        print("geometry", L, len(j), "measured centres, independent filter agrees")
    for p in (0, 1):
        m = Z.MPS.random(24, p, 20, np.random.default_rng(9900+p))
        m.schmidt_form()
        W = np.zeros((1, 24))
        W[0, 4:6] = [.35, .65]
        j, v, _ = triple(m, W, False)
        means = matrix(m, [3], False)[0]
        errors = check_overlap(v, means, j, W), repeat(v)
        assert max(errors) < 1.e-11
        print("parity", p, "archive and energy repeat", *[f"{x:.4g}" for x in errors])


if __name__ == "__main__":
    if len(sys.argv) == 1:
        synthetic()
    else:
        report(int(sys.argv[1]), *sys.argv[2:])
