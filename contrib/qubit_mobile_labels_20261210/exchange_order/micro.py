"""Independent microscopic chain + nested formal Schur hierarchy with energy parameter.

Own implementation (does not import the sibling algebra.py; check_against_sibling.py compares).
Bit j of an integer state = occupation of site j. b^dag = |1><0|.
Microscopic bond on (j, j+1):
  v n n + u/2 (n x 1 + 1 x n) + [ t b_j b^dag_(j+1) (moves right) + p b^dag b^dag
  + f/2 (b^dag x 1 + 1 x b^dag) + a n_j b^dag_(j+1) + b b^dag_j n_(j+1) + h.c. ]
H(eps) = sum_k eps^k H_k, H_k = ring sum of bond_k + scalar_k * L * 1.
"""
import numpy as np
from scipy import sparse

KEYS = ('v', 'u', 't', 'p', 'f', 'a', 'b')


def bond4(v=0., u=0., t=0j, p=0j, f=0j, a=0j, b=0j):
    """4x4 bond matrix in basis index 2*n_left + n_right (independently written)."""
    h = np.zeros((4, 4), complex)
    # diagonal
    for nl in (0, 1):
        for nr in (0, 1):
            h[2*nl+nr, 2*nl+nr] += v*nl*nr + u/2*(nl+nr)
    def add(row, col, amp):
        h[row, col] += amp
        h[col, row] += np.conj(amp)
    add(1, 2, t)            # |01> <- |10| : particle moves left->right
    add(3, 0, p)            # pair creation
    add(2, 0, f/2); add(3, 1, f/2)   # create on left site (right empty/occupied)
    add(1, 0, f/2); add(3, 2, f/2)   # create on right site
    add(3, 2, a)            # n_left b^dag_right : |11> <- |10>
    add(3, 1, b)            # b^dag_left n_right : |11> <- |01>
    return h


def ring(L, h):
    """Embed a 4x4 bond on every bond of a periodic ring, vectorised over all 2^L states."""
    s = np.arange(1 << L, dtype=np.int64)
    rows, cols, vals = [], [], []
    for j in range(L):
        k = (j+1) % L
        col = 2*((s >> j) & 1) + ((s >> k) & 1)
        base = s & ~((1 << j) | (1 << k))
        for r in range(4):
            amp = h[r, col]
            nz = amp != 0
            rows.append(base[nz] | ((r >> 1) << j) | ((r & 1) << k))
            cols.append(s[nz]); vals.append(amp[nz])
    rows = np.concatenate(rows); cols = np.concatenate(cols); vals = np.concatenate(vals)
    return sparse.csr_matrix((vals, (rows, cols)), shape=(1 << L,)*2)


def default_jets(q, alpha=0j, beta=0j, tau=0j, mu6=0.):
    """Coefficient dictionary per order, as in resonant_liquids/higher_jets.series (q=1 or 3)."""
    u6, t6, c6 = (50., -24., 2.) if q == 1 else (332/3, -80., 18.)
    ra = np.real(alpha); rb = np.real(beta)
    J = {0: dict(v=1.), 1: dict(a=1., b=-1.), 2: dict(u=2., t=-1., p=q),
         3: dict(p=alpha),
         4: dict(u=-(4+4*q+2*q*q), t=2+2*q, p=beta, s=q*q),
         5: dict(u=-(4+4*q)*ra, t=2*ra, s=2*q*ra),
         6: dict(u=u6-mu6-2*abs(alpha)**2-(4+4*q)*rb, t=t6+2*rb+tau,
                 s=abs(alpha)**2+2*q*rb-c6)}
    return J


def add_jets(J, extra):
    """extra: {order: {key: value}} added on top of J (copies)."""
    out = {k: dict(v) for k, v in J.items()}
    for k, d in extra.items():
        out.setdefault(k, {})
        for key, val in d.items():
            out[k][key] = out[k].get(key, 0) + val
    return out


def microscopic(L, J, order, energy=0.):
    """List of sparse H_k, k=0..order; energy e enters as -e*1 at order 6 (E = eps^6 e)."""
    dim = 1 << L
    I = sparse.identity(dim, dtype=complex, format='csr')
    H = []
    for k in range(order+1):
        d = J.get(k, {})
        M = sparse.csr_matrix((dim, dim), dtype=complex)
        bd = {key: d[key] for key in KEYS if key in d}
        if any(np.abs(list(bd.values()))) if bd else False:
            M = ring(L, bond4(**bd))
        if d.get('s', 0):
            M = M + d['s']*L*I
        if k == 6 and energy:
            M = M - energy*I
        H.append(M.tocsr())
    return H


def maxabs(A):
    if sparse.issparse(A):
        A = A.tocsr(); A.eliminate_zeros()
        return float(np.max(np.abs(A.data), initial=0.))
    return float(np.max(np.abs(A), initial=0.))


def schur(Hs, keep, tol=1e-12):
    """Formal Schur complement series for leading diagonal Hs[0]; keep = kernel indices.
    X_n = D^{-1}(B_n - sum_{k=1}^{n-1} C_k X_{n-k}),  S_n = A_n - sum_{k=1}^{n-1} B_k^dag X_{n-k}."""
    dim = Hs[0].shape[0]
    rem = np.setdiff1d(np.arange(dim), keep)
    d = np.asarray(Hs[0].diagonal())[rem].real
    assert np.min(d) > 1e-9
    Dinv = sparse.diags(1/d)
    A = [h[keep][:, keep] for h in Hs]
    B = [h[rem][:, keep].tocsr() for h in Hs]
    C = [h[rem][:, rem].tocsr() for h in Hs]
    X = [None]
    S = [A[0]]
    for n in range(1, len(Hs)):
        rhs = B[n].copy()
        for k in range(1, n):
            rhs = rhs - C[k] @ X[n-k]
        Xn = (Dinv @ rhs).tocsr()
        Xn.data[np.abs(Xn.data) < tol] = 0; Xn.eliminate_zeros()
        X.append(Xn)
        s = A[n].copy()
        for k in range(1, n):
            s = s - B[k].conj().T @ X[n-k]
        s = sparse.csr_matrix(s)
        S.append(s)
    return S


def hierarchy(L, J, order, energy=0., tol=1e-9):
    """Three static eliminations (blockade, order-2, order-4 constraints).
    Returns (states on final space P4, F) with F[j] = effective coefficient of order 4+j
    of the energy-dependent Schur complement of H - eps^6 e."""
    H = microscopic(L, J, order, energy)
    diag0 = np.asarray(H[0].diagonal()).real
    assert maxabs(H[0] - sparse.diags(H[0].diagonal())) < tol
    keep = np.flatnonzero(np.abs(diag0) < tol)
    words = np.arange(1 << L)[keep]
    info = {'P_dim': len(keep)}
    S = schur(H, keep)
    info['order1_on_P'] = maxabs(S[1])
    S = S[2:]
    for stage, name in ((2, 'P2'), (4, 'P4')):
        lead = S[0]
        info['offdiag_order%d' % stage] = maxabs(lead - sparse.diags(lead.diagonal()))
        dg = np.asarray(lead.diagonal()).real
        info['min_diag_order%d' % stage] = float(dg.min())
        keep = np.flatnonzero(np.abs(dg) < tol)
        S = schur(S, keep)
        words = words[keep]
        info[name + '_dim'] = len(keep)
        if stage == 2:
            info['order3_on_P2'] = maxabs(S[1])
            S = S[2:]
    info['order4_on_P4'] = maxabs(S[0]); info['order5_on_P4'] = maxabs(S[1])
    return words, S, info
