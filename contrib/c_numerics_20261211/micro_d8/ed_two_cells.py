"""Charge-resolved sparse Lanczos ED of the literal bond (bond.py restricted to the exact wall
sector) on the open chain P[n+2]P[n+2]P (two cells, full on-site energies at the ends), and
extraction of the effective code Hamiltonian in the one-fermion sector (charge Q=2) by
des Cloizeaux projection of the lowest 2n eigenvectors onto the 2n code states.
The inter-cell block is compared with lambda^2 g^2 T (band.py) by singular values
(gauge invariant under the diagonal sign/Jordan-Wigner gauge)."""
import sys, json, time
from itertools import product
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from micro_model import layout, onsite_energies, WALL, BULK
import bond as B
from band import transfer


def sector_hamiltonian(p, N, Qsec):
    n = p["n"]; kinds = layout(n, N)
    letters = [WALL if k == "W" else BULK for k in kinds]
    shape = [len(l) for l in letters]
    strides = np.array([int(np.prod(shape[i+1:])) for i in range(len(shape))])
    q = np.zeros(shape, dtype=np.int16)
    for i, l in enumerate(letters):
        s = [1]*len(shape); s[i] = len(l)
        q = q + np.array([B.CHARGE[x] for x in l], dtype=np.int16).reshape(s)
    sec = np.nonzero(q.ravel() == Qsec)[0]
    digits = np.array(np.unravel_index(sec, shape)).T  # (dim, nsites)
    bnd = B.full_bond(p["w"], p["D"], p["g"], p["lam"], p["U"], field=p.get("field", 0.0),
                      a=p.get("a", 4.0), termination=p.get("termination", 0.0), wall_mu=p.get("wall_mu", 0.0))
    L = B.LETTERS; bnd4 = bnd.reshape(8, 8, 8, 8)
    rows, cols, vals = [], [], []
    diag = np.zeros(len(sec))
    E = onsite_energies(p)
    for i in range(len(kinds)-1):
        la, lb = letters[i], letters[i+1]
        for (x0, x1), (y0, y1) in product(product(range(len(la)), range(len(lb))), repeat=2):
            c = bnd4[L.index(la[y0]), L.index(lb[y1]), L.index(la[x0]), L.index(lb[x1])]  # <y|h|x>
            if c == 0:
                continue
            m = (digits[:, i] == x0) & (digits[:, i+1] == x1)
            src = np.nonzero(m)[0]
            if (x0, x1) == (y0, y1):
                diag[src] += c
                continue
            new = sec[src] + (y0-x0)*strides[i] + (y1-x1)*strides[i+1]
            dst = np.searchsorted(sec, new)
            rows.append(dst); cols.append(src); vals.append(np.full(len(src), c))
    for i in (0, len(kinds)-1):  # missing half on-site energies at the ends
        e = np.array([E[x] for x in letters[i]])*0.5
        diag += e[digits[:, i]]
    H = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(len(sec), len(sec))).tocsr() + sp.diags(diag)
    return H, sec, letters, shape


def code_index(sec, letters, shape, st):
    ix = np.ravel_multi_index([letters[s].index(x) for s, x in enumerate(st)], shape)
    j = int(np.searchsorted(sec, ix)); assert sec[j] == ix
    return j


def run(p):
    n = p["n"]
    t0 = time.time()
    H, sec, letters, shape = sector_hamiltonian(p, 2, 2)
    herm = abs(H - H.T).max()
    k = 2*n + 4
    ev, V = eigsh(H, k=k, which="SA", tol=1e-14, ncv=60)
    o = np.argsort(ev); ev, V = ev[o], V[:, o]
    codes = []
    for cell in range(2):
        for i in range(n):
            st = []
            for c in range(2):
                st += ["P", "0"] + ["1" if (c == cell and j == i) else "0" for j in range(n)] + ["0"]
            st.append("P")
            codes.append(code_index(sec, letters, shape, st))
    m = 2*n
    O = V[codes, :m]
    S = O @ O.T
    w_, U_ = np.linalg.eigh(S)
    Sinvh = U_ @ np.diag(w_**-0.5) @ U_.T
    Heff = Sinvh @ O @ np.diag(ev[:m]) @ O.T @ Sinvh
    T = transfer(n, p["D"], p["a"], p["w"], p.get("termination", 0.0))
    scale = p["lam"]**2*p["g"]**2
    blk = Heff[:n, n:]
    return dict(p=p, dim=len(sec), hermiticity=float(herm), seconds=time.time()-t0, evals=ev.tolist(),
                gap_code_to_next=float(ev[m]-ev[m-1]), code_weight=np.linalg.eigvalsh(S).tolist(),
                sv_micro=(np.linalg.svd(blk, compute_uv=False)/scale).tolist(),
                sv_band=np.linalg.svd(T, compute_uv=False).tolist(),
                Heff_over_scale=((Heff - np.trace(Heff)/m*np.eye(m))/scale).tolist(), T=T.tolist())


if __name__ == "__main__":
    r = run(json.loads(sys.argv[1]))
    print(json.dumps(r, indent=1))
