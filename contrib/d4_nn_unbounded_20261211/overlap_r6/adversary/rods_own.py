"""Own two-species rod ED (open chain; species-major fermions => no signs for NN hops on OBC).
Rods: left ends, length s; pair at distance r<s pays U (unlike, incl r=0) or U+dV (like, r>=1; r=0 Pauli).
Usage as module: energy(L, Na, Nb, s, U, dV)."""
import numpy as np, itertools, scipy.sparse as sp, scipy.sparse.linalg as sla
from math import comb
def masks(L, N):
    return np.array(sorted(sum(1 << p for p in c) for c in itertools.combinations(range(L), N)), dtype=np.int64)
def energy(L, Na, Nb, s, U, dV, k=1, t=1.0, pbc=False):
    MA, MB = masks(L, Na), masks(L, Nb)
    ia = {m: i for i, m in enumerate(MA)}; ib = {m: i for i, m in enumerate(MB)}
    nA, nB = len(MA), len(MB); D = nA*nB
    bits = lambda M: ((M[:, None] >> np.arange(L)) & 1).astype(np.int8)
    oA, oB = bits(MA), bits(MB)
    def pairE(o1, o2, like):
        e = np.zeros((o1.shape[0], o2.shape[0]))
        for r in range(0 if not like else 1, s):
            v = U + (dV if like and r > 0 else 0)
            for x in range(L):
                for y in ([x + r] if r > 0 else [x]) + ([x - r] if (r > 0 and not like) else []):
                    if pbc: y %= L
                    if 0 <= y < L:
                        e += v*np.outer(o1[:, x], o2[:, y])
        return e
    eAA = np.diag(pairE(oA, oA, True)); eBB = np.diag(pairE(oB, oB, True))
    eAB = pairE(oA, oB, False)
    diag = (eAA[:, None] + eBB[None, :] + eAB).ravel()
    rows, cols, vals = [], [], []
    def hops(M, imap, N):
        R, C, V = [], [], []
        for i, m in enumerate(M):
            for x in range(L - (0 if pbc else 1)):
                y = (x + 1) % L
                if ((m >> x) & 1) != ((m >> y) & 1):
                    nm = m ^ ((1 << x) | (1 << y))
                    sg = 1.0
                    if pbc and y == 0: sg = (-1.0)**(N - 1)
                    R.append(imap[nm]); C.append(i); V.append(-t*sg)
        return sp.csr_matrix((V, (R, C)), shape=(len(M), len(M)))
    HA, HB = hops(MA, ia, Na), hops(MB, ib, Nb)
    H = sp.kron(HA, sp.identity(nB)) + sp.kron(sp.identity(nA), HB) + sp.diags(diag)
    if D <= 1500:
        w = np.linalg.eigvalsh(H.toarray()); return w[:k]
    w = sla.eigsh(H.tocsr(), k=k, which='SA', tol=1e-11)[0]; return np.sort(w)
if __name__ == '__main__':
    import sys
    # sanity: s=1, U=0 free fermions, OBC
    L = 8; e = np.sort(-2*np.cos(np.pi*np.arange(1, L+1)/(L+1)))
    print('free', energy(L, 2, 2, 1, 0.0, 0.0)[0], 2*e[:2].sum())
    # Hubbard 2-site check
    print('hub2', energy(2, 1, 1, 1, 4.0, 0.0, k=4), (4 - np.sqrt(16 + 16))/2)
