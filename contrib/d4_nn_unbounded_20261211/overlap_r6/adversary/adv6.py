"""Round-6 adversary toolkit (own code; imports nothing from teammates).
Translation-invariant NN chain on C^d given a d^2 x d^2 bond h, configuration basis.
 - full or BFS-reachable sector (Krylov in the product basis = exact fragmentation structure)
 - sparse H, ground states, entanglement profile, chord fit, even-L Casimir
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla

def terms(h, d, tol=1e-13):
    h = np.asarray(h); out = {}
    for i in range(d*d):
        for j in range(d*d):
            if abs(h[i, j]) > tol: out[(i, j)] = h[i, j]
    return out  # (row=final ab, col=initial ab)

def digits(idx, d, L):
    idx = np.asarray(idx, dtype=np.int64); D = np.empty((len(idx), L), dtype=np.int64)
    x = idx.copy()
    for s in range(L-1, -1, -1):
        D[:, s] = x % d; x //= d
    return D  # site 0 most significant

def bond_list(L, pbc):
    return [(j, j+1) for j in range(L-1)] + ([(L-1, 0)] if pbc else [])

def apply_offdiag(idx, h, d, L, pbc):
    """yield (src, dst, amp) arrays for all off-diagonal moves from configs idx."""
    D = digits(idx, d, L); P = d**(L-1-np.arange(L))
    T = terms(h, d); srcs, dsts, amps = [], [], []
    for (a, b) in bond_list(L, pbc):
        ab = D[:, a]*d + D[:, b]
        for (fin, ini), v in T.items():
            if fin == ini: continue
            m = ab == ini
            if not m.any(): continue
            na, nb = divmod(fin, d)
            new = idx[m] + (na - D[m, a])*P[a] + (nb - D[m, b])*P[b]
            srcs.append(idx[m]); dsts.append(new); amps.append(np.full(m.sum(), v))
    if not srcs:
        return np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0)
    return np.concatenate(srcs), np.concatenate(dsts), np.concatenate(amps)

def diag_energy(idx, h, d, L, pbc):
    D = digits(idx, d, L); hd = np.real_if_close(np.diag(np.asarray(h)))
    E = np.zeros(len(idx), dtype=hd.dtype)
    for (a, b) in bond_list(L, pbc):
        E = E + hd[D[:, a]*d + D[:, b]]
    return E

def reach(seeds, h, d, L, pbc, maxn=5_000_000):
    """BFS closure of seed configurations under off-diagonal moves."""
    seen = set(int(s) for s in seeds); front = np.array(sorted(seen), dtype=np.int64)
    while len(front):
        _, dst, _ = apply_offdiag(front, h, d, L, pbc)
        new = set(np.unique(dst).tolist()) - seen
        seen |= new
        if len(seen) > maxn: raise RuntimeError('sector too large')
        front = np.array(sorted(new), dtype=np.int64)
    return np.array(sorted(seen), dtype=np.int64)

def components(h, d, L, pbc, idx=None):
    """connected components of the off-diagonal graph on idx (default: full space)."""
    import scipy.sparse.csgraph as cg
    if idx is None: idx = np.arange(d**L, dtype=np.int64)
    pos = {int(x): i for i, x in enumerate(idx)} if len(idx) < d**L else None
    src, dst, _ = apply_offdiag(idx, h, d, L, pbc)
    if pos is None:
        s, t = src, dst
    else:
        s = np.array([pos[int(x)] for x in src]); t = np.array([pos[int(x)] for x in dst])
    G = sp.coo_matrix((np.ones(len(s)), (s, t)), shape=(len(idx), len(idx)))
    n, lab = cg.connected_components(G, directed=False)
    return n, lab

def build(idx, h, d, L, pbc):
    idx = np.asarray(idx, dtype=np.int64); N = len(idx)
    src, dst, amp = apply_offdiag(idx, h, d, L, pbc)
    si = np.searchsorted(idx, src); di = np.searchsorted(idx, dst)
    ok = (di < N) & (idx[np.minimum(di, N-1)] == dst)
    if not ok.all(): raise RuntimeError('sector not closed')
    E = diag_energy(idx, h, d, L, pbc)
    dt = complex if (np.iscomplexobj(amp) or np.iscomplexobj(E)) else float
    H = sp.coo_matrix((amp, (di, si)), shape=(N, N), dtype=dt) + sp.diags(E.astype(dt))
    return H.tocsr()

def lowest(H, k=4):
    if H.shape[0] <= 2000:
        w, v = np.linalg.eigh(H.toarray()); return w[:k], v[:, :k]
    w, v = sla.eigsh(H, k=k, which='SA', tol=1e-12, maxiter=200000)
    o = np.argsort(w); return w[o], v[:, o]

def ent_profile(psi, idx, d, L):
    full = np.zeros(d**L, dtype=psi.dtype); full[idx] = psi
    S = []
    for l in range(1, L):
        s = np.linalg.svd(full.reshape(d**l, d**(L-l)), compute_uv=False)**2
        s = s[s > 1e-15]; S.append(-(s*np.log(s)).sum())
    return np.array(S)

def chord_c(S, L, pbc=True, lmin=2):
    ls = np.arange(1, L)
    x = np.log((L if pbc else 2*L)/np.pi*np.sin(np.pi*ls/L)); k = 3 if pbc else 6
    m = (ls >= lmin) & (ls <= L-lmin)
    A = np.vstack([x[m], np.ones(m.sum())]).T
    return np.linalg.lstsq(A, S[m], rcond=None)[0][0]*k

def bond_from_moves(d, diag=None, moves=()):
    """moves: list of ((a,b),(a2,b2),amp) meaning amp |a2 b2><a b| + h.c."""
    h = np.zeros((d*d, d*d), dtype=complex)
    if diag is not None:
        for (a, b), e in diag.items(): h[a*d+b, a*d+b] += e
    for (a, b), (a2, b2), t in moves:
        h[a2*d+b2, a*d+b] += t; h[a*d+b, a2*d+b2] += np.conj(t)
    if np.allclose(h.imag, 0): h = h.real
    return h
