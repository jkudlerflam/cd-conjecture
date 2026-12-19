"""Use three-point predictions on separated time-derivative two-point rows."""
from pathlib import Path
import json
from argparse import ArgumentParser
import numpy as np
from numpy.linalg import norm, eigvals
from reference import BRANCHES
from detuned import read, write
from speeds import window

BASE = Path(__file__).resolve().parents[2]/"runs"/"typhon"


def collect(key):
    L = int(key[-3:])
    folder = (Path(__file__).resolve().parents[1]/"qubit_current_moments_20261219"/"smooth"
              if L == 128 else BASE/"qubit-observables-20261219")
    source, = folder.glob("four_L"+str(L)+"_P"+str(int(key.startswith("odd")))+"_*smooth.npz")
    with np.load(source) as a:
        meta = json.loads(str(a['extra']))
        grid, c = a["grid"], a["corr"]
    assert meta["probes"] == ["n","D1","K1","D2","dn","dD1","dK1","dD2","h","j"]
    p, = (BASE/f"cd-flux-{key}-20261219a"/"results").glob("*.npz")
    with np.load(p) as a:
        old = json.loads(str(a["extra"]))
    for name in ("run", "source_sha256", "record_sha256", "tag"):
        assert meta[name] == old[name]
    assert max(meta["internal_err"], meta["entropy_err"]) < 1e-8
    d1 = np.array([-1., 9, -45, 0, 45, -9, 1])/60
    d2 = np.array([2., -27, 270, -490, 270, -27, 2])/180
    rows, index = [], []
    rs = range(28, 57, 4) if L == 128 else range(32, 113, 8)
    for i, (x, w) in enumerate(grid):
        ix, wx = window(x, w)
        for r in rs:
            if r < 6*(w-1)+8:
                continue
            j, z = window(x+r, w)
            assert j[0] >= ix[-1]+8 and j[-1]+3 < L-2
            Y = c[i, j[None, :]+np.arange(-3, 4)[:, None], :8, :8]
            a = np.einsum("j,tjab->tab", z, Y)
            der = np.einsum("k,kij->ij", d1, a)
            dd = np.einsum("k,kij->ij", d2, a)
            dist = j[None]-ix[:, None]
            m3, m4 = [wx@(1./dist**k)@z for k in (3, 4)]
            rows.append([der[:4, :4]/m3, -a[3, :4, 4:]/m3, der[4:, :4]/m4,
                         -a[3, 4:, 4:]/m4, dd[:4, :4]/m4])
            index.append([int(x), int(w), r])
    meta["index"] = index
    write(".", "wave_"+key, meta, dict(rows=np.array(rows)))


def dataset(key, rank=2):
    meta, v = read("wave_"+key)
    index = np.array(meta["index"])
    w = np.unique(index[:, 1])[rank]
    mask = index[:, 1] == w
    return w, [r.reshape(-1, 4) for r in v["rows"][mask].transpose(1, 0, 2, 3)]


def forms(sol):
    W = np.hstack(sol['F'])
    R = np.linalg.inv(W)
    v = np.ravel(sol["speeds"])
    V = W@np.diag(v*np.tile([1., -1.], 2))@R
    G = R.T@np.diag(v)@R
    D = G@V
    np.testing.assert_allclose(D, D.T, atol=1e-11)
    return V, G, D


def errors(data, V):
    A, B, C, D, E = data
    return [norm(x-y)/norm(y) for x, y in
            ((A@V.T, B), (C@V.T, D), (E@V.T@V.T, D))]


def best(data):
    return np.linalg.lstsq(data[0], data[1], rcond=None)[0].T


def report(key):
    print(key)
    fits = json.loads(Path("four_witnesses.json").read_text())[key]
    for rank in (1, 2):
        w, rows = dataset(key, rank)
        V0 = best(rows)
        print("width", w, "design", len(rows[0]), "condition", f"{np.linalg.cond(rows[0]):.5g}")
        print("transport spectrum", *(f"{v:.6g}" for v in np.sort(eigvals(V0))))
        for label, v in [("direct", V0)]+[
                (k, forms(fits["all "+k+" 2 balanced"])[0]) for k in ("raw", "unit")]:
            print(label, *(f"{v:.7f}" for v in errors(rows, v)))


if __name__ == "__main__":
    cmd = ArgumentParser()
    cmd.add_argument("keys", nargs="+", choices=BRANCHES)
    cmd.add_argument("--collect", action="store_true")
    args = cmd.parse_args()
    for key in args.keys:
        if args.collect:
            collect(key)
        report(key)
