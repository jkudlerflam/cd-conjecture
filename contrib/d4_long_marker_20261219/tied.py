"""Integer-metric guard with one scale for both one-hole emissions."""
from fractions import Fraction as F
from itertools import product
import numpy as np


def residual(k):
    return F(0) if k <= 3 else F(1, 4) + (k - 4)*F(2, 7)


def stack(k):
    # Independent construction in uncompressed edge and output-word coordinates.
    carrier = list(map("".join, product("AB", repeat=k)))
    rows = [(s,i) for s in carrier for i in range(k-1) if s[i:i+2] != "AA"]
    index = {pair:j for j,pair in enumerate(rows)}
    filled = {s:j for j,s in enumerate(carrier[1:])}
    charged = np.zeros((len(rows), len(filled)))
    for j,(s,i) in enumerate(rows):
        charged[j,filled[s]] = 1
    target = np.zeros(len(rows))
    fast = {}
    for i in range(k-1):
        target[index["A"*i+"AB"+"A"*(k-2-i),i]] = -1
        for s in carrier:
            pair = s[i:i+2]
            if pair not in ("BA","BB"):
                continue
            y = s[:i]+("A0" if pair == "BA" else "0A")+s[i+2:]
            if not any(uv in y for uv in ("AB","BA","BB")):
                fast.setdefault(y,np.zeros(len(rows)))[index[s,i]] = 1
    data = np.column_stack([*fast.values(),target])
    q = np.linalg.qr(charged,mode="reduced")[0]
    projected = data - q@(q.T@data)
    if k == 2:
        assert np.linalg.norm(projected) < 1.e-12
        return
    assert len(fast) == k+2
    W,u = projected[:,:-1],projected[:,-1]
    lam = np.linalg.lstsq(W,-u,rcond=None)[0]
    v = W@lam+u
    g = W.T@W
    assert np.max(np.abs(g-np.diag(np.diag(g)))) < 1.e-12
    assert np.min(np.diag(g)) > .499999
    for s,z in zip(fast,lam):
        i = 1+s.index("0")
        exact = (0 if "B" in s or i < 3 else
                 -1 if i == k else -.5 if i == k-1 else -3/7)
        assert abs(z-exact) < 1.e-12
    assert np.linalg.norm(W.T@v) < 1.e-12
    assert abs(v@v-float(residual(k))) < 1.e-12
    print(k,len(fast),"min %.5f"%min(np.diag(g)),"residual",residual(k))


if __name__ == "__main__":
    for k in range(2,9):
        stack(k)
    w = F(1,4)
    for n in range(1,201):
        delta = w/(6*(n+2)**2)
        m = 2*w+3*delta
        for k in range(2,130):
            cost = m-(w+delta)*(k-1)+residual(k)
            assert cost == 0 if k == 4 else cost >= delta
        assert w+delta < F(13,50)
    for edges in range(32,64):
        assert residual(edges+1) > F(21,80)*edges
    print("short prices N=1..200, long shares at 32..63 edges OK")
