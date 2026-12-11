"""Range-R generalisation of exchange_order/micro.py.

Adds one-site-translation-invariant jets  eps^k * sum_x T_x(w)  with w an arbitrary 2^R x 2^R
Hermitian matrix on sites x..x+R-1 (local index = sum_j n_{x+j} 2^j; bit j of a ring state = site j),
on top of the default NN chain micro.default_jets(q).  The nested static Schur hierarchy and the
energy-dependent H_eff are re-implemented here on an explicit list of microscopic orders H_k so that
any operator can be inserted at any order (logic identical to micro.hierarchy / effective.heff).
"""
import os, sys
import numpy as np
from scipy import sparse
HERE = os.path.dirname(os.path.abspath(__file__))
EX = os.path.join(HERE, '..', '..', 'qubit_mobile_labels_20261210', 'exchange_order')
sys.path.insert(0, EX)
import micro                       # noqa: E402
from micro import default_jets, add_jets, schur, maxabs, schur_block   # noqa: E402,F401

SING = {'C': np.array([[0, 0], [1, 0]], complex),   # b^dag : |1><0|
        'A': np.array([[0, 1], [0, 0]], complex),   # b
        'N': np.array([[0, 0], [0, 1]], complex),   # n
        'E': np.array([[1, 0], [0, 0]], complex),   # 1-n
        'I': np.eye(2, dtype=complex),
        'X': np.array([[0, 1], [1, 0]], complex),
        'Y': np.array([[0, -1j], [1j, 0]], complex),
        'Z': np.array([[1, 0], [0, -1]], complex)}


def local(R, factors):
    """factors: {offset: letter}; returns 2^R x 2^R matrix (site offset j = bit j)."""
    M = np.ones((1, 1), complex)
    for j in range(R - 1, -1, -1):          # kron with highest bit first
        M = np.kron(M, SING[factors.get(j, 'I')])
    return M


def term(R, coef, factors, herm=True):
    w = coef * local(R, factors)
    return w + w.conj().T if herm else w


def ring_local(L, w):
    """sum_x T_x(w) on the periodic ring of L sites (sparse 2^L x 2^L)."""
    R = int(round(np.log2(w.shape[0])))
    s = np.arange(1 << L, dtype=np.int64)
    rows, cols, vals = [], [], []
    nz = np.argwhere(np.abs(w) > 1e-15)
    for x in range(L):
        sites = [(x + j) % L for j in range(R)]
        assert len(set(sites)) == R
        cidx = np.zeros_like(s)
        mask = 0
        for j, site in enumerate(sites):
            cidx |= ((s >> site) & 1) << j
            mask |= 1 << site
        base = s & ~mask
        for r, c in nz:
            sel = cidx == c
            if not sel.any():
                continue
            outbits = 0
            for j, site in enumerate(sites):
                outbits |= ((int(r) >> j) & 1) << site
            rows.append(base[sel] | outbits); cols.append(s[sel])
            vals.append(np.full(sel.sum(), w[r, c]))
    if not rows:
        return sparse.csr_matrix((1 << L, 1 << L), dtype=complex)
    return sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                             shape=(1 << L,) * 2)


def build(L, J, extra, order, energy=0.):
    """Default/NN jets J (micro conventions) plus extra = {order: [w (local matrix), ...]}."""
    H = micro.microscopic(L, J, order, energy)
    for k, ws in extra.items():
        if k > order:
            continue
        for w in ws:
            H[k] = (H[k] + ring_local(L, w)).tocsr()
    return H


def hierarchy_H(H, tol=1e-9):
    """As micro.hierarchy, on an explicit list H."""
    L = int(round(np.log2(H[0].shape[0])))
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


def staged_H(H, tol=1e-9, stop2=False):
    """As micro.staged (non-diagonal PD leading blocks allowed), on an explicit list H."""
    L = int(round(np.log2(H[0].shape[0])))
    d0 = np.asarray(H[0].diagonal()).real
    keep = np.flatnonzero(np.abs(d0) < tol)
    out = {'P': np.arange(1 << L)[keep]}
    S = schur(H, keep)
    out['order1_on_P'] = maxabs(S[1])
    S = [s.toarray() if sparse.issparse(s) else s for s in S[2:]]
    out['S'] = S
    lead = S[0]
    keep2 = np.flatnonzero(np.abs(lead).max(axis=1) < tol)
    out['P2'] = out['P'][keep2]
    K, m2 = schur_block(S, keep2)
    out['K'] = K; out['min_gap2'] = m2
    out['order3_on_P2'] = maxabs(K[1])
    if stop2:
        return out
    K2 = K[2:]
    lead = K2[0]
    keep4 = np.flatnonzero(np.abs(lead).max(axis=1) < tol)
    out['P4'] = out['P2'][keep4]
    F, m4 = schur_block(K2, keep4)
    out['F'] = F; out['min_gap4'] = m4
    return out


def dense(M):
    return M.toarray() if hasattr(M, 'toarray') else np.asarray(M)


def heff_H(builder, order, staged=False):
    """builder(energy) -> list H.  Returns words, h (orders 6..order), A, B, info, as effective.heff.
    staged=True uses the PD-block elimination (needed if a jet makes the order-2/4 blocks non-diagonal)."""
    if staged:
        o0 = staged_H(builder(0.)); o1 = staged_H(builder(1.))
        w0, F0, info = o0['P4'], o0['F'], {k: v for k, v in o0.items() if k in ('min_gap2', 'min_gap4', 'order1_on_P', 'order3_on_P2')}
        F1 = o1['F']; assert (o1['P4'] == w0).all()
        F0 = F0[:order - 3]; F1 = F1[:order - 3]
    else:
        w0, F0, info = hierarchy_H(builder(0.))
        w1, F1, _ = hierarchy_H(builder(1.))
        assert (w0 == w1).all()
    F0 = [dense(f) for f in F0]; F1 = [dense(f) for f in F1]
    n = order - 4 + 1
    assert len(F0) == n, (len(F0), n)
    A = [F0[j] for j in range(2, n)]
    B = [-(F1[j] - F0[j]) for j in range(2, n)]
    info['F4'] = maxabs(F0[0]); info['F5'] = maxabs(F0[1])
    d = A[0].shape[0]; I = np.eye(d)
    info['B6_minus_1'] = maxabs(B[0] - I)
    K = len(A)
    Y = [I]
    for m in range(1, K):
        rest = np.zeros((d, d), complex)
        for i in range(m + 1):
            for j in range(m + 1 - i):
                k = m - i - j
                if (i == m and j == 0) or (k == m and j == 0):
                    continue
                if i < len(Y) and k < len(Y):
                    rest += Y[i] @ B[j] @ Y[k]
        Y.append(-rest / 2)
    h = []
    for m in range(K):
        s = np.zeros((d, d), complex)
        for i in range(m + 1):
            for j in range(m + 1 - i):
                s += Y[i] @ A[j] @ Y[m - i - j]
        h.append(s)
    info['herm_err'] = [maxabs(x - x.conj().T) for x in h]
    return w0, h, A, B, info


def pauli_string(w, tol=1e-12):
    """Expand a local matrix in Pauli strings (site offset 0 first). Returns {string: coef}."""
    R = int(round(np.log2(w.shape[0])))
    out = {}
    import itertools
    for lab in itertools.product('IXYZ', repeat=R):
        P = local(R, {j: c for j, c in enumerate(lab)})
        c = np.trace(P.conj().T @ w) / (1 << R)
        if abs(c) > tol:
            out[''.join(lab)] = complex(c)
    return out
