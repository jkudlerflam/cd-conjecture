"""Round-5 adversary toolkit (own code, imports nothing from teammates).
NN chain on C^n: sparse H from a bond (n^2 x n^2), OBC/PBC, optional diagonal-charge sector.
Ground state, entanglement profile, chord-CC fit, connected operator Schmidt rank."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
import itertools

def osr(h, n, tol=1e-10, connected=True):
    """operator Schmidt rank of bond h on C^n (x) C^n; connected removes 1(x)A and A(x)1 parts."""
    h = np.asarray(h).reshape(n, n, n, n)
    R = h.transpose(0, 2, 1, 3).reshape(n*n, n*n)   # (i i') x (j j')
    if connected:
        e = np.eye(n).reshape(-1)/np.sqrt(n)
        Pp = np.eye(n*n) - np.outer(e, e)
        R = Pp @ R @ Pp
    s = np.linalg.svd(R, compute_uv=False)
    return int((s > tol*max(1, s[0])).sum()), s

def build_H(h, n, L, pbc=False, basis=None):
    """H = sum_j h_{j,j+1}. basis: optional array of configuration indices (sector); returns sparse H in that basis."""
    h = sp.csr_matrix(np.asarray(h))
    N = n**L
    if basis is None:
        rows, cols, vals = [], [], []
        bonds = [(j, j+1) for j in range(L-1)] + ([(L-1, 0)] if pbc else [])
        H = sp.csr_matrix((N, N))
        for (a, b) in bonds:
            H = H + bond_op(h, n, L, a, b)
        return H.tocsr()
    raise NotImplementedError

def bond_op(h, n, L, a, b):
    # reorder so the bond acts on sites a,b with a<b adjacent or (L-1,0)
    if b == a+1:
        return sp.kron(sp.kron(sp.identity(n**a), h), sp.identity(n**(L-b-1)), format='csr')
    # wrap bond: sites L-1 and 0 ; h acts as h[(s_{L-1}, s_0),(s'_{L-1}, s'_0)]
    hd = h.toarray().reshape(n, n, n, n)  # (a b a' b')
    op = None
    # sum over operator Schmidt decomposition
    R = hd.transpose(0, 2, 1, 3).reshape(n*n, n*n)
    U, s, Vh = np.linalg.svd(R)
    out = sp.csr_matrix((n**L, n**L), dtype=complex if np.iscomplexobj(hd) else float)
    for k in range(len(s)):
        if s[k] < 1e-13: break
        A = (U[:, k]*s[k]).reshape(n, n); B = Vh[k].reshape(n, n)
        out = out + sp.kron(sp.kron(sp.csr_matrix(B), sp.identity(n**(L-2))), sp.csr_matrix(A), format='csr')
    return out

def ground(H, k=2, v0=None):
    w, v = sla.eigsh(H, k=k, which='SA', v0=v0, tol=1e-11, maxiter=100000)
    o = np.argsort(w); return w[o], v[:, o]

def ent_profile(psi, n, L):
    S = []
    for l in range(1, L):
        M = psi.reshape(n**l, n**(L-l))
        s = np.linalg.svd(M, compute_uv=False)**2
        s = s[s > 1e-15]
        S.append(-(s*np.log(s)).sum())
    return np.array(S)

def chord_c(S, L, pbc, lmin=1, drop=0):
    """fit S(l) = c/k log(chord) + const; k=3 PBC, 6 OBC (chord with 2L)."""
    ls = np.arange(1, L)
    if pbc:
        x = np.log(L/np.pi*np.sin(np.pi*ls/L)); k = 3
    else:
        x = np.log(2*L/np.pi*np.sin(np.pi*ls/L)); k = 6
    m = (ls >= lmin) & (ls <= L-lmin)
    A = np.vstack([x[m], np.ones(m.sum())]).T
    co = np.linalg.lstsq(A, S[m], rcond=None)[0]
    return co[0]*k

def midc(S1, L1, S2, L2, pbc=True):
    k = 3 if pbc else 6
    return k*(S2[L2//2-1]-S1[L1//2-1])/np.log(L2/L1)
