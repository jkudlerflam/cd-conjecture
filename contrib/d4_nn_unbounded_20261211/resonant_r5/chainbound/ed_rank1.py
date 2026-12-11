"""ed_rank1.py -- literal ring ED of the rank-one UV chain (m = 2, n = 8) vs lam^2 x Heisenberg ring.
README section 3.3.  Claude Opus 5.5 for Sal Pace, 2026-12-11.
Run: python ed_rank1.py L eps1 eps2 ...   (L = 6: ~1-3 min per eps)
"""
import sys, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
import rank1_universal as R
from osr import swap



def ring(hb, h1, d, L):
    H = sp.csr_matrix((d ** L, d ** L))
    hb = sp.csr_matrix(hb); h1 = sp.csr_matrix(h1)
    for j in range(L):
        H = H + sp.kron(sp.kron(sp.identity(d ** j), h1), sp.identity(d ** (L - 1 - j)))
    for j in range(L - 1):
        H = H + sp.kron(sp.kron(sp.identity(d ** j), hb), sp.identity(d ** (L - 2 - j)))
    # wrap bond: permute so that sites (L-1, 0) are adjacent: use explicit construction via reshape
    T = hb.toarray().reshape(d, d, d, d)
    idx = np.arange(d ** L).reshape([d] * L)
    rows, cols, vals = [], [], []
    nz = np.argwhere(np.abs(T) > 1e-14)
    for a2, b2, a, b in nz:           # site L-1: a -> a2, site 0: b -> b2
        src = idx[(b,) + (slice(None),) * (L - 2) + (a,)].reshape(-1)
        dst = idx[(b2,) + (slice(None),) * (L - 2) + (a2,)].reshape(-1)
        rows.append(dst); cols.append(src); vals.append(np.full(src.size, T[a2, b2, a, b]))
    W = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(d ** L, d ** L))
    return (H + W).tocsr()


if __name__ == '__main__':
    L = int(sys.argv[1]); epss = [float(x) for x in sys.argv[2:]] or [0.3, 0.15]
    M = R.build(2)
    n = M['n']
    P, _ = swap(2)
    Hh = ring(P, np.zeros((2, 2)), 2, L)
    eh = np.sort(np.linalg.eigvalsh(Hh.toarray()))
    gh = eh - eh[0]
    print(f"Heisenberg (swap) ring L={L}: (E-E0) = {np.round(gh[:8], 4)}")
    for eps in epss:
        lam = eps / (np.linalg.norm(M['A'], 2) * np.linalg.norm(M['B'], 2))
        H0 = M['H0'].copy(); H0[:2, :2] -= lam ** 2 * M['onsite2']
        H = ring(lam * np.kron(M['A'], M['B']), H0, n, L) / lam ** 2
        t0 = time.time()
        w = sla.eigsh(H, k=8, which='SA', tol=1e-12, ncv=60, maxiter=100000, return_eigenvectors=False)
        w = np.sort(w)
        print(f"UV rank-one ring L={L}, eps={eps}: (E-E0)/lam^2 = {np.round(w - w[0], 4)}  ({time.time() - t0:.0f}s)",
              flush=True)
