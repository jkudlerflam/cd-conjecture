"""Certified joint errors for the five transport arrays, energy and flux."""
from pathlib import Path
import json
import numpy as np
from flint import arb, arb_mat, ctx

from detuned import read
from wave_bounds import mat, norm, positive
from transport import rows, project
from wick_four import data


PAIRS = list(zip(*np.triu_indices(4)))
SPEEDS = {"even128": [48, 49, 318, 319],
          "even256": [60, 61, 305, 306],
          "odd256": [63, 64, 304, 305]}


def symmetric(u):
    g = arb_mat(4,4)
    assert len(u) == 10
    for (i,j), t in zip(PAIRS,u):
        g[int(i),int(j)] = g[int(j),int(i)] = t
    return g


def flatten(X):
    return arb_mat([[X[int(i),int(j)]] for i,j in PAIRS])


def vertices(key):
    """Use exact rational middle filters on the archived binary64 insertions."""
    info, v = read("wick_"+key)
    L, w, start = info['run']['L'], info["width"], info["centres"][0]
    assert (L,w) in ((128,5),(256,9))
    assert info["centres"] == list(range(start,L-start))
    z = np.array([1])
    for _ in range(6):
        z = np.convolve(z,np.ones(w,dtype=int))
    assert sum(z) == w**6
    def filt(bond):
        W = np.zeros((3,len(info["centres"])+int(bond)),dtype=int)
        for r in range(3):
            c = L//2+(r-1)*(L//32)
            lo = c-3*(w-1)-start
            if bond:
                W[r,lo:lo+len(z)] = 2*z
            else:
                W[r,lo-1:lo+len(z)] = np.convolve(z,[1,1])
        assert np.all(W.sum(axis=1) == 2*w**6)
        return mat(W)/arb(2*w**6)
    def table(name,scale):
        p = v[name]
        W = filt(name == "vertex")
        values = W*mat(p.reshape(len(p),-1))*scale
        return values
    A, B = [table(k,-L**2) for k in ("arm_left","arm_right")]
    h,f = [table(k,arb.pi()*2*L**4) for k in ("vertex","flux")]
    for X,Y in zip([A,B,h,f],data(key)):
        np.testing.assert_allclose(np.array(X.tolist(),float).ravel(), Y.ravel(),
                                   atol=2.e-12,rtol=1.e-12)
    design = []
    for r in range(3):
        for u,v in np.ndindex(12,12):
            design.append([A[r,4*u+int(i)]*B[r,4*v+int(j)] +
                           (0 if i==j else A[r,4*u+int(j)]*B[r,4*v+int(i)])
                           for i,j in PAIRS])
    return arb_mat(design), arb_mat([[t] for t in h.entries()]), arb_mat([[t] for t in f.entries()])


def root_test(key,G,D):
    assert positive(G)
    for s in (-1,1):
        for j,k in enumerate(SPEEDS[key]):
            assert (D-G*(arb(k*s)/1000)).det()*(1,-1,-1,1)[j] > 0


def check(key):
    case = json.loads(Path("seven.json").read_text())[key]
    L,h,f = vertices(key)
    M = L.transpose()*L
    assert M.det() > 0
    optimum = M.solve(L.transpose()*f)
    floor = norm(L*optimum-f)/norm(f)
    G = mat(case["G"])
    assert all(t.is_zero() for t in (G-G.transpose()).entries())
    if "D" in case:
        assert np.array_equal(case["D"],np.asarray(case["D"]).T)
    D = mat(case["D"]) if "D" in case else symmetric(optimum.entries())
    root_test(key,G,D)
    T = D*G.inv()
    Z = rows(key)
    F,_ = project(Z,T,list(map(arb,case["weights"][:5])))
    errors = [norm(x-y)/norm(y) for x,y in zip(F,Z)]
    errors += [norm(L*flatten(g)-y)/norm(y) for g,y in ((G,h),(D,f))]
    print(key,"flux floor",floor.str(13))
    print("errors",*(a.str(10) for a in errors))
    if key.endswith("256"):
        assert all(e < floor for e in errors[:-1])
        t = arb({"even256":2903912974,"odd256":2828147709}[key])
        assert t/10**11 < floor < (t+1)/10**11
    else:
        assert all(e < arb("0.03289094") for e in errors)


if __name__ == "__main__":
    ctx.prec = 192
    for key in SPEEDS:
        check(key)
