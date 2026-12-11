"""Adversarial reviewer's own microscopic ring + nested static Schur series (independent code).

Does not import any team code. Bit j of an integer = occupation of site j.
Bond (j, j+1) on order k carries parameters v,u,t,p,f,a,b (bond-dependent allowed) in the
convention of the study:  v n n + u/2 (n1 + 1n) + [t b_j b^dag_{j+1} + p b^dag b^dag
+ f/2 (b^dag 1 + 1 b^dag) + a n_j b^dag_{j+1} + b b^dag_j n_{j+1} + h.c.].
Counterterms are one-body operators with period-P site/bond dependence, fitted on N<=1.
"""
import numpy as np
from scipy import sparse

KEYS = ('v', 'u', 't', 'p', 'f', 'a', 'b')


def bondmat(v=0., u=0., t=0j, p=0j, f=0j, a=0j, b=0j):
    h = np.zeros((4, 4), complex)
    for nl in (0, 1):
        for nr in (0, 1):
            h[2*nl+nr, 2*nl+nr] = v*nl*nr + u/2*(nl+nr)
    def add(r, c, x):
        h[r, c] += x; h[c, r] += np.conj(x)
    add(1, 2, t); add(3, 0, p)
    add(2, 0, f/2); add(3, 1, f/2); add(1, 0, f/2); add(3, 2, f/2)
    add(3, 2, a); add(3, 1, b)
    return h


def ring_op(L, mats):
    """mats[j]: 4x4 matrix on bond (j, j+1 mod L); None to skip."""
    s = np.arange(1 << L, dtype=np.int64)
    R, C, V = [], [], []
    for j in range(L):
        h = mats[j]
        if h is None or not np.any(h):
            continue
        k = (j+1) % L
        col = 2*((s >> j) & 1) + ((s >> k) & 1)
        base = s & ~((1 << j) | (1 << k))
        for r in range(4):
            amp = h[r, col]; nz = amp != 0
            R.append(base[nz] | ((r >> 1) << j) | ((r & 1) << k)); C.append(s[nz]); V.append(amp[nz])
    if not R:
        return sparse.csr_matrix((1 << L,)*2, dtype=complex)
    return sparse.csr_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(1 << L,)*2)


def build(L, jets):
    """jets[k] = list (length L) of dicts of bond params (or a single dict -> uniform)."""
    H = []
    for k, J in enumerate(jets):
        if isinstance(J, dict):
            J = [J]*L
        H.append(ring_op(L, [bondmat(**J[j]) if J[j] else None for j in range(L)]))
    return H


def ct_ops(L, P):
    """Real-parameter basis of one-body ops with period P: n on sublattice, hop on bond class (re,im),
    creation on sublattice (re,im), identity."""
    ops = []
    for c in range(P):
        sel = [j for j in range(L) if j % P == c]
        # n_j: put as bond (j,j+1) left occupation
        m = [None]*L
        for j in sel:
            m[j] = bondmat(u=0.)
            m[j][2, 2] += 1; m[j][3, 3] += 1
        ops.append(ring_op(L, m))
    for c in range(P):
        for ph in (1., 1j):
            m = [None]*L
            for j in range(L):
                if j % P == c:
                    m[j] = bondmat(t=ph)
            ops.append(ring_op(L, m))
    for c in range(P):
        for ph in (1., 1j):
            m = [None]*L
            for j in range(L):
                if j % P == c:
                    h = np.zeros((4, 4), complex)
                    # b^dag on left site j (both right states)
                    h[2, 0] += ph; h[0, 2] += np.conj(ph); h[3, 1] += ph; h[1, 3] += np.conj(ph)
                    m[j] = h
            ops.append(ring_op(L, m))
    ops.append(sparse.identity(1 << L, dtype=complex, format='csr'))
    return ops


def schur(Hs, keep):
    """Formal Schur series; Hs[0] vanishes on keep, PD on complement. Returns list of dense blocks on keep."""
    dim = Hs[0].shape[0]
    rem = np.setdiff1d(np.arange(dim), keep)
    issp = sparse.issparse(Hs[0])
    if issp:
        H0 = Hs[0].tocsr()
        D = H0[rem][:, rem]
        off = D - sparse.diags(D.diagonal())
        assert abs(off).max() < 1e-12 if off.nnz else True
        dinv = sparse.diags(1/np.asarray(D.diagonal()).real)
        solve = lambda M: dinv @ M
        sub = lambda M, r, c: M[r][:, c]
    else:
        D = Hs[0][np.ix_(rem, rem)]
        ev = np.linalg.eigvalsh(D); assert ev.min() > 1e-9, ev.min()
        Dinv = np.linalg.inv(D); solve = lambda M: Dinv @ M
        sub = lambda M, r, c: M[np.ix_(r, c)]
    A = [sub(h, keep, keep) for h in Hs]
    B = [sub(h, rem, keep) for h in Hs]
    C = [sub(h, rem, rem) for h in Hs]
    X = [None]; S = [A[0]]
    for n in range(1, len(Hs)):
        rhs = B[n].copy()
        for k in range(1, n):
            rhs = rhs - C[k] @ X[n-k]
        X.append(solve(rhs))
        s = A[n].copy()
        for k in range(1, n):
            s = s - B[k].conj().T @ X[n-k]
        S.append(s.toarray() if sparse.issparse(s) else np.asarray(s))
    return S


def popcount(x):
    return np.array([bin(int(v)).count('1') for v in x])


def kernel_rows(M, tol=1e-9):
    return np.flatnonzero(np.abs(M).max(axis=1) < tol)


def fit_ct(Sk, states, ops_K):
    """Fit real theta so that Sk + sum theta_i O_i vanishes on N<=1 rows/cols of the kernel."""
    sel = np.flatnonzero(popcount(states) <= 1)
    ix = np.ix_(sel, sel)
    Acols = [O[ix].ravel() for O in ops_K]
    A = np.array(Acols).T
    rhs = -Sk[ix].ravel()
    Ar = np.vstack([A.real, A.imag]); br = np.concatenate([rhs.real, rhs.imag])
    th, *_ = np.linalg.lstsq(Ar, br, rcond=None)
    return th, float(np.abs(Ar @ th - br).max())


def pipeline(L, jets, P=1, upto=6, verbose=False, tol=1e-9):
    """jets: list of order-0..upto bond params. Fits ct at orders 2..upto. Returns dict."""
    jets = list(jets) + [dict()]*(upto+1-len(jets))
    base = build(L, jets)
    ops = ct_ops(L, P)
    ct = [sparse.csr_matrix(base[0].shape, dtype=complex) for _ in range(upto+1)]
    info = {}
    allst = np.arange(1 << L)
    d0 = np.asarray(base[0].diagonal()).real
    Pk = np.flatnonzero(np.abs(d0) < tol)

    def run(stage_to):
        H = [base[k] + ct[k] for k in range(upto+1)]
        S = schur(H, Pk)
        out = {'S1': S[1]}
        if stage_to == 2:
            return out, S
        Sp = S[2:]
        P2 = kernel_rows(Sp[0], tol)
        S2 = schur(Sp, P2)
        out['P2'] = P2
        if stage_to == 4:
            return out, (S, Sp, P2, S2)
        Spp = S2[2:]
        P4 = kernel_rows(Spp[0], tol)
        S3 = schur(Spp, P4)
        out['P4'] = P4
        return out, (S, Sp, P2, S2, Spp, P4, S3)

    def opsK(idx):
        return [O[Pk][:, Pk].toarray()[np.ix_(idx, idx)] for O in ops]

    # order 2 ct
    _, S = run(2)
    info['order1_on_P'] = float(np.abs(S[1]).max())
    th, r = fit_ct(S[2], allst[Pk], opsK(np.arange(len(Pk))))
    ct[2] = sum(t*O for t, O in zip(th, ops)); info['ct2'] = th; info['ct2_res'] = r
    _, (S, Sp, P2, S2) = run(4)
    st2 = allst[Pk][P2]
    info['P2'] = st2
    ev = np.linalg.eigvalsh(Sp[0]); info['order2_min_eig'] = float(ev.min())
    # order 3 ct on P2
    th, r = fit_ct(S2[1], st2, opsK(P2))
    ct[3] = sum(t*O for t, O in zip(th, ops)); info['ct3_res'] = r
    _, (S, Sp, P2, S2) = run(4)
    info['order3_on_P2'] = float(np.abs(S2[1]).max())
    th, r = fit_ct(S2[2], st2, opsK(P2))
    ct[4] = sum(t*O for t, O in zip(th, ops)); info['ct4_res'] = r
    _, (S, Sp, P2, S2) = run(4)
    info['K4'] = S2[2]
    info['levelK'] = S2
    if upto < 6:
        return info
    # P4 requires K4 PSD
    ev = np.linalg.eigvalsh(S2[2]); info['order4_min_eig'] = float(ev.min())
    _, (S, Sp, P2, S2, Spp, P4, S3) = run(6)
    st4 = st2[P4]; info['P4'] = st4
    P2inP = P2
    idx4 = P2inP[P4]
    th, r = fit_ct(S3[1], st4, opsK(idx4))
    ct[5] = sum(t*O for t, O in zip(th, ops)); info['ct5_res'] = r
    _, (S, Sp, P2, S2, Spp, P4, S3) = run(6)
    info['K5'] = S3[1]
    th, r = fit_ct(S3[2], st4, opsK(idx4))
    info['ct6'] = th
    ct[6] = sum(t*O for t, O in zip(th, ops)); info['ct6_res'] = r
    _, (S, Sp, P2, S2, Spp, P4, S3) = run(6)
    info['K6'] = S3[2]
    return info


def sites(x, L):
    return [j for j in range(L) if (x >> j) & 1]


def gaps_of(x, L):
    s = sites(x, L)
    if len(s) < 2:
        return []
    return [(s[(i+1) % len(s)] - s[i]) % L for i in range(len(s))]
