"""Compare independent derivative transport with energy and flux forms."""
from pathlib import Path
from argparse import ArgumentParser
import json
import numpy as np
from numpy.linalg import norm
from scipy.optimize import nnls

from wick_four import BRANCHES, data, fit, apply
from wick import strip
from folded import geometry
from wave import forms, dataset, best
from transport import load, reciprocal


def fixture(key, degree):
    L = int(key[-3:])
    sol = json.loads(Path("four_witnesses.json").read_text())[key]["all raw 2 balanced"]
    V, G, D = forms(sol)
    (z,_), (y,_) = geometry(L,False)[2:]
    # The strip helper gives the unaveraged flux. Construct H at bond centres directly.
    a, b, _, f = strip(L, y, sol)
    l, r = strip(L, z, sol)[:2]
    h = l@G@r.transpose(0,2,1)
    np.testing.assert_allclose(a@D@b.transpose(0,2,1), f, atol=1.e-10)
    np.testing.assert_allclose(V.T@G, D, atol=1.e-12)
    vals = (apply(L, y, a, degree), apply(L, y, b, degree),
            apply(L, z, h, degree, True), apply(L, y, f, degree))
    return V.T, vals


def predict(vals, T):
    a, b, h, f = vals
    G = fit(a,b,h)[0]
    def design(X):
        return a@X@b.transpose(0,2,1)
    def err(M, obs):
        return norm(M-obs)/norm(obs)
    # Use the two possible orders separately. Both give D in the ideal model.
    x, y = design(T@G), design(G@T.T)
    return err(design(G),h), err(x,f), err(y,f), err((x+y)/2,f), norm(x-y)/norm(f)


def positive_fit(vals, T):
    a, b, h, f = vals
    v, W = np.linalg.eig(T)
    assert np.max(abs(v.imag)) < 1.e-9
    v, W = v.real, W.real
    assert np.min(np.diff(np.sort(v))) > 1.e-6
    H = np.einsum('yik,yjk->yijk',a@W,b@W).reshape(-1,4)
    F = H*v
    B = np.vstack([H/norm(h), F/norm(f)])
    z = np.r_[h.ravel()/norm(h), f.ravel()/norm(f)]
    c, _ = nnls(B,z)
    return norm(H@c-h.ravel())/norm(h), norm(F@c-f.ravel())/norm(f), min(c)


def report(key, synthetic=False):
    print(key, "fixture" if synthetic else "observed")
    for d in (0,2,4):
        if synthetic:
            T, vals = fixture(key,d)
            tests = {"known": T}
        else:
            vals = data(key,d)
            tests = {"first": best(dataset(key)[1]).T, "five": reciprocal(load(key)["T"])}
            if key.endswith("256"):
                tests["joint"] = reciprocal(load("even256+odd256")["T"])
        for label, T in tests.items():
            row = (*predict(vals,T),*positive_fit(vals,T))
            print(d, label, *(f"{x:.7g}" for x in row))


if __name__ == "__main__":
    cmd = ArgumentParser()
    cmd.add_argument("keys", nargs="+", choices=BRANCHES)
    cmd.add_argument("--synthetic", action="store_true")
    args = cmd.parse_args()
    for key in args.keys:
        report(key, args.synthetic)
