"""Charge-resolved Lanczos ED of the literal bond (bond.py, restricted wall sector) on the
open chain P[n+2]P[n+2]P (two cells), and extraction of the effective code Hamiltonian in
the one-fermion sector (charge Q=2) by des Cloizeaux projection onto the 2n code states.
Compares the inter-cell block with lambda^2 g^2 T (band.py) via singular values."""
import sys, json, time
import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator
from micro_model import reference_apply, layout, WALL, BULK
import bond as B
from band import transfer

def run(p, nev=None, Qsec=2):
    n = p["n"]; kinds = layout(n, 2)
    letters = [WALL if k == "W" else BULK for k in kinds]
    shape = [len(l) for l in letters]
    q = np.zeros(shape)
    for i, l in enumerate(letters):
        s = [1]*len(shape); s[i] = len(l)
        q = q + np.array([B.CHARGE[x] for x in l]).reshape(s)
    sec = np.nonzero(q.ravel() == Qsec)[0]
    full = np.zeros(int(np.prod(shape)))
    def mv(v):
        full[:] = 0; full[sec] = v
        return reference_apply(p, full.reshape(shape), kinds).ravel()[sec]
    # end half-energies: reference_apply already adds the missing halves -> full on-site energies
    Op = LinearOperator((len(sec), len(sec)), matvec=mv, dtype=float)
    k = nev or 2*n + 4
    t0 = time.time()
    ev, V = eigsh(Op, k=k, which="SA", tol=1e-13)
    o = np.argsort(ev); ev, V = ev[o], V[:, o]
    # code states with one fermion: 0 b0..b_{n-1} 0 in each cell, walls P
    codes = []
    for cell in range(2):
        for i in range(n):
            st = []
            for c in range(2):
                st.append("P"); st.append("0")
                st += ["1" if (c == cell and j == i) else "0" for j in range(n)]
                st.append("0")
            st.append("P")
            ix = np.ravel_multi_index([letters[s].index(x) for s, x in enumerate(st)], shape)
            codes.append(int(np.searchsorted(sec, ix)))
    m = 2*n
    O = V[codes, :m]                       # code x eigen
    S = O @ O.T
    w_, U_ = np.linalg.eigh(S)
    Sinvh = U_ @ np.diag(w_**-0.5) @ U_.T
    Heff = Sinvh @ O @ np.diag(ev[:m]) @ O.T @ Sinvh
    T = transfer(n, p["D"], p["a"], p["w"], p.get("termination", 0.0))
    scale = p["lam"]**2*p["g"]**2
    blk = Heff[:n, n:]
    res = dict(p=p, dim=len(sec), seconds=time.time()-t0, evals=ev.tolist(),
               code_weight=np.diag(S).tolist(),
               sv_micro=(np.linalg.svd(blk, compute_uv=False)/scale).tolist(),
               sv_band=np.linalg.svd(T, compute_uv=False).tolist(),
               Heff_over_scale=(Heff/scale).tolist(), T=T.tolist())
    return res

if __name__ == "__main__":
    p = json.loads(sys.argv[1])
    r = run(p)
    print(json.dumps(r, indent=1))
