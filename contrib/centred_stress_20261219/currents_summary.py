"""Fixed probe choices for the interacting projected inverse response."""
from ring_currents import NAMES, PAIRS
from collections import defaultdict
from pathlib import Path
import csv
import numpy as np

HERE = Path(__file__).resolve().parent
SETS = ((1,), (1,3), (1,2), (1,4), (1,2,3,4))


def load(path):
    L,h = path.stem.split("_")[1:]
    base = HERE/"stress"/f"stress_{L}_{h}.csv"
    key = lambda r: (int(r["parity"]),int(r["m0"]),int(r["n"]))
    with base.open() as f:
        originals = {key(r):r for r in csv.DictReader(f) if r["vmax"]=="inf"}
    with path.open() as f:
        for r in csv.DictReader(f):
            p,m,n = key(r)
            old = originals.pop((p,m,n))
            assert float(r["residual"])<1.e-8 and abs(float(r["E0"])-float(old["E0"]))<1.e-8
            G = np.zeros((5,5),complex)
            for i,j in PAIRS:
                name = NAMES[i]+"_"+NAMES[j]
                G[i,j] = complex(float(r[name+"_re"]),float(r[name+"_im"]))
                G[j,i] = G[i,j].conjugate()
            assert np.linalg.eigvalsh(G).min()>-1.e-10
            diag = np.sqrt(np.diag(G).real)
            assert abs(G.imag/np.outer(diag,diag)).max()<1.e-8
            a = 2*float(r["h"])
            prev = np.array([float(old[k]) for k in ("BB","ReBF","FF")])
            now = G[[0,0,1],[0,1,1]].real*np.array([1,a,a*a])*12/abs(n)
            np.testing.assert_allclose(now,prev,rtol=1.e-7,atol=1.e-7)
            yield int(L),float(r["h"]),n,G
    assert not originals


def project(G,selected):
    H = G[np.ix_(selected,selected)]
    w = G[list(selected),0]
    answer = G[0,0].real-np.vdot(w,np.linalg.solve(H,w)).real
    assert answer>=-1.e-8
    return answer


def summary():
    means = defaultdict(list)
    evs = defaultdict(list)
    for path in sorted((HERE/"currents").glob("currents_*.csv")):
        for L,h,n,G in load(path):
            key = L,h,abs(n)
            means[key].append([project(G,k)*12/abs(n) for k in SETS])
            evs[key].append(np.linalg.eigvalsh(G[1:,1:])[::-1]*(4*np.pi**2*abs(n)/L**2))
    print("order", " ".join("/".join(NAMES[i] for i in inds) for inds in SETS))
    for L,h in sorted({k[:2] for k in means}):
        s = [np.mean(means[L,h,m],axis=0) for m in (1,2,3)]
        assert all(x.shape==(len(SETS),) for x in s)
        print(L,h)
        for m,x in enumerate(s,1):
            vals = np.mean(evs[L,h,m],axis=0)
            print(" S",m," ".join("%.6f"%t for t in x),"|"," ".join("%.6g"%t for t in vals))
        for m in (2,3):
            u = (m*m*s[m-1]-s[0])/(m*m-1)
            print(" C",m," ".join("%.6f"%t for t in u))


if __name__=="__main__":
    summary()
