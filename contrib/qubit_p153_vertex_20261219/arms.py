"""Predict endpoint to centre covariance matrices from the earlier strip fits."""
from pathlib import Path
import json
import sys
import numpy as np
from numpy.linalg import norm
from audit import TAGS
from detuned import read
from folded import geometry, kernel, normalize, pack


def data(L):
    meta, vals = read(TAGS[L])
    y = (np.array(meta["centres"])+.5)/L
    middle, weights = geometry(L)[-1]
    w = np.zeros((3, len(y)))
    pos = np.searchsorted(y, middle)
    np.testing.assert_allclose(y[pos], middle)
    w[:, pos] = weights
    np.testing.assert_allclose(w@y, [.5-1/32, .5, .5+1/32])
    # Axis order is side, endpoint centre, middle centre, outer probe, middle probe.
    def side(key):
        a = -L**2*vals[key][:, 2:6]
        return np.einsum("cb,biaj->acij", w, a.reshape(len(y), 4, 3, 4)).swapaxes(-2, -1)
    arms = np.stack([side("centre_left"), side("centre_right")])
    return arms, pack(L, meta["centres"], vals)


def factors(L, speeds):
    left, right, _, middle = geometry(L)
    y, wy = middle
    v = np.asarray(speeds)
    f = v[::-1]/v.sum()
    def side(arm):
        x, wx = arm
        return (wx@kernel(x, y, f)@wy.T).transpose(2, 3, 0, 1)
    return np.stack([side(left), side(right)])


def predict(L, sol):
    return sum(W@factors(L, s)@W.T for W, s in
               zip(np.asarray(sol["F"]), sol["speeds"], strict=True))


def test(L, train):
    arms, rows = data(L)
    print("evaluation", L, "training", train)
    fits = json.loads(Path(f"phase{train}.json").read_text())["fits"]
    reduced = json.loads(Path(f"two{train}.json").read_text())
    for metric in ("raw", "unit"):
        scale = normalize(rows, "all", metric)[0]
        a = arms*scale
        print(metric, "PT floor", f"{norm(a-a[::-1, :, ::-1])/(2*norm(a)):.7f}")
        for label, sol in ([(f"CHF {k}", fits[f"all {metric} {k}"]) for k in
                            ("1 free", "2 equal", "2 balanced", "2 free")]+
                           [(f"CH 2 {k}", reduced[f"{metric} {k}"])
                            for k in ("balanced", "free")]):
            p = predict(L, sol)
            np.testing.assert_allclose(p, p[::-1, :, ::-1], rtol=1.e-12, atol=1.e-12)
            delta = p*scale-a
            errors = [norm(delta)/norm(a)]
            errors += [norm(delta[:, i])/norm(a[:, i]) for i in range(3)]
            print(label, *(f"{e:.7f}" for e in errors))


if __name__ == "__main__":
    test(int(sys.argv[1]), int(sys.argv[-1]))
