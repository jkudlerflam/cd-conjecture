"""Combine the four-term archived three-point and new two-point contractions."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np
from numpy.linalg import norm
from detuned import weight, read, write
from folded import geometry
from wick import analyze, fit
from arms import predict
from reference import archived, BRANCHES

BASE = Path(__file__).resolve().parents[2]/"runs"/"typhon"


def combine(key, label="a"):
    # For the combine step only. The resulting CSV and JSON suffice for analyses.
    L, _ = archived(key)
    xs, w, W = weight(L)
    path = BASE/f"cd-four-arms-{key}-20261219{label}"/"results"
    source, = path.glob("*_arms.csv")
    meta, vals = read(source.with_suffix(""))
    assert meta["anchors"] == xs.tolist() and meta["width"] == w
    assert meta["run"]["model"] == dict(name="fourterm", delta=.1875, hfield=1.783)
    assert meta["probes"] == ["n", "D1", "K1", "D2"]
    assert max(meta["entropy_err"], meta["internal_err"]) < 1.e-8
    mid = np.asarray(meta["centres"])
    check = []
    print(key, meta["tag"], "Schmidt", meta["entropy_err"], "cut", meta["internal_err"])
    for what in ("vertex", "flux"):
        stem = BASE/f"cd-{what}-{key}-20261219a"/"results"
        with np.load(stem/(meta["tag"]+"_"+what+".npz"), allow_pickle=False) as z:
            old = json.loads(str(z["extra"]))
            for k in ("tag", "probes", "run", "source_sha256", "record_sha256"):
                assert old[k] == meta[k]
            assert max(old["entropy_err"], old["internal_err"]) < 1.e-8
            assert np.max(abs(W-z["W"])) < 1.e-14
            sites = np.r_[mid[0]-1, mid] if what == "vertex" else mid
            np.testing.assert_array_equal(z["bonds"], sites)
            for k, a in zip("abc", ("left", "right", "corr")):
                check.append(float(np.max(abs(z[k]-vals[a]))))
            vals[what] = z["v"]
    meta["match"] = max(check)
    assert meta["match"] < 1.e-10
    print("overlap of endpoints and C", meta["match"])
    write(".", "wick_"+key, meta, vals)


def apply(L, y, values, degree, bond=False):
    mid, f = geometry(L, False)[2 if bond else 3]
    ii = np.searchsorted(y, mid)
    np.testing.assert_allclose(y[ii], mid)
    out = []
    for j, w in enumerate(f):
        s = 32*(mid-(.5+(j-1)/32))
        X = np.vander(s, degree+1, increasing=True)
        target = np.eye(degree+1)[0]
        v = (X@np.linalg.solve((X.T*w)@X, target))*w
        np.testing.assert_allclose(v@X, target, atol=1.e-11)
        out.append(np.tensordot(v, values[ii], axes=1))
    return np.stack(out)


def data(key, degree=0):
    L, (C, H, F) = archived(key)
    meta, vals = read("wick_"+key)
    assert meta["run"]["L"] == L
    x = np.asarray(meta["centres"])
    y = (x+.5)/L
    z = np.r_[x[0], x+1]/L
    a, b = [-L**2*apply(L, y, vals[k], degree) for k in ("arm_left", "arm_right")]
    h = 2*np.pi*L**4*apply(L, z, vals["vertex"], degree, True)
    f = 2*np.pi*L**4*apply(L, y, vals["flux"], degree)
    if degree == 0:
        np.testing.assert_allclose(C, -L**2*vals["corr"].reshape(
            3, 4, 3, 4).transpose(0, 2, 1, 3).reshape(9, 4, 4), atol=1.e-9)
        for p, q in ((h, H), (f, F)):
            pred = p.reshape(3, 3, 4, 3, 4).transpose(0, 1, 3, 2, 4).reshape(27, 4, 4)
            np.testing.assert_allclose(q, pred, atol=1.e-9, rtol=1.e-10)
    return a, b, h, f


def report(keys):
    for k in keys:
        print(k, flush=True)
        for d in (0, 2, 4):
            vals = data(k, d)
            print("filter degree", d)
            g, j = analyze(vals)
            if d:
                continue
            obs = np.stack([x.reshape(3,3,4,4).swapaxes(0,1) for x in vals[:2]])
            print("PT relative floor", f"{norm(obs-obs[::-1,:,::-1])/(2*norm(obs)):.7g}")
            fits = json.loads(Path("four_witnesses.json").read_text())
            for train in keys:
                sol = fits[train]["all raw 2 balanced"]
                delta = predict(int(k[-3:]), sol)-obs
                print("arms trained on", train, f"{norm(delta)/norm(obs):.7g}")
            for l in keys:
                if k == l:
                    continue
                a, b, h, f = data(l)
                err = [norm(a@M@b.transpose(0, 2, 1)-Y)/norm(Y) for M, Y in ((g,h), (j,f))]
                print("predict", l, *(f"{e:.7f}" for e in err))


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("names", nargs="+", choices=BRANCHES)
    parser.add_argument("--combine", action="store_true")
    args = parser.parse_args()
    if args.combine:
        for key in args.names:
            combine(key)
    report(args.names)
