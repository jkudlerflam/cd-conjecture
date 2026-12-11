#!/usr/bin/env python3
"""Exact-compiler feasibility for a fixed (possibly entangled) block code, WITHOUT termwise invariance.

Setting: block code C = span(V), V: C^d -> (C^2)^l (any rank-d matrix; only span(V) matters, see README).
Qubit ring L = l N, H = sum_i T^i Q T^{-i}, Q on r consecutive qubits (arbitrary complex matrix).
Exactness (ungapped):  H V^{(x)N} = V^{(x)N} (P_N(h) + beta)  for all N >= N0, for ALL bonds h in M_d (x) M_d.

Local reduction (telescoping lemma, README):  with m = ceil((l-1+r)/l) blocks,
    Y(Q) - (V(x)V h)(x)V^{m-2}  =  B (x) V - V (x) B      for some B : (C^d)^{(m-1)} -> (C^2)^{l(m-1)},
where Y(Q) = sum_{p<l} (Q on qubits [p,p+r) (x) 1) V^{(x)m}.  This is linear in (Q, B) for fixed V and h.
feasibility(V) returns the relative residual  max over basis bonds h of  dist(target_h, range A) / |target_h|.
"""
import numpy as np
import scipy.sparse as sp
from functools import reduce


def kronpow(V, m):
    return reduce(np.kron, [V] * m)


def build(V, l, r, indep=False):
    """indep=True: a separate Q_p for each phase p mod l (relaxation: block-periodic H)."""
    D, d = V.shape
    assert D == 2 ** l
    m = max(2, -(-(l - 1 + r) // l))
    n = m * l
    Vm = kronpow(V, m)                       # (2^n, d^m)
    R = d ** m
    rows = (2 ** n) * R
    cols = []
    # Q part: unknown Q[a,b], a,b in 2^r
    qblocks = None
    for p in range(l):
        Lp, Rp = 2 ** p, 2 ** (n - p - r)
        T = Vm.reshape(Lp, 2 ** r, Rp, R)     # [L, b, R, s]
        # coefficient of Q[a,b] at row (L,a,R,s) is T[L,b,R,s]
        Lidx, bidx, Ridx, sidx = np.meshgrid(np.arange(Lp), np.arange(2 ** r), np.arange(Rp), np.arange(R), indexing='ij')
        vals = T[Lidx, bidx, Ridx, sidx].ravel()
        Lr, br, Rr, sr = Lidx.ravel(), bidx.ravel(), Ridx.ravel(), sidx.ravel()
        a = np.arange(2 ** r)
        # for each a: row = ((L*2^r + a)*Rp + R)*R + s ; col = a*2^r + b
        rr = (((Lr[None, :] * 2 ** r + a[:, None]) * Rp + Rr[None, :]) * R + sr[None, :]).ravel()
        cc = (a[:, None] * 2 ** r + br[None, :]).ravel()
        vv = np.broadcast_to(vals[None, :], (2 ** r, vals.size)).ravel()
        M = sp.csr_matrix((vv, (rr, cc)), shape=(rows, 4 ** r))
        if indep:
            qblocks = M if qblocks is None else sp.hstack([qblocks, M])
        else:
            qblocks = M if qblocks is None else qblocks + M
    # B part: unknown B[x', s'] , x' in 2^{l(m-1)}, s' in d^{m-1}
    nb = (2 ** (l * (m - 1))) * d ** (m - 1)
    Bid = sp.identity(nb, format='csr')
    # B (x) V : vec index ordering: rows are (x, s) with x = (x', x_last), s=(s', s_last)
    # Represent operators as matrices X[x, s]; vec(X) = X.ravel() (row-major).  (B(x)V)[x,s] = B[x',s'] V[xl,sl]
    # build via explicit index maps
    def emb_left():   # B (x) V
        xp, sp_, xl, sl = np.meshgrid(np.arange(2 ** (l * (m - 1))), np.arange(d ** (m - 1)), np.arange(D), np.arange(d), indexing='ij')
        row = ((xp * D + xl) * R + sp_ * d + sl).ravel()
        col = (xp * d ** (m - 1) + sp_).ravel()
        return sp.csr_matrix((V[xl, sl].ravel(), (row, col)), shape=(rows, nb))

    def emb_right():  # V (x) B
        x0, s0, xp, sp_ = np.meshgrid(np.arange(D), np.arange(d), np.arange(2 ** (l * (m - 1))), np.arange(d ** (m - 1)), indexing='ij')
        row = ((x0 * 2 ** (l * (m - 1)) + xp) * R + s0 * d ** (m - 1) + sp_).ravel()
        col = (xp * d ** (m - 1) + sp_).ravel()
        return sp.csr_matrix((V[x0, s0].ravel(), (row, col)), shape=(rows, nb))
    Bm = -(emb_left() - emb_right())        # move to LHS:  Y - B(x)V + V(x)B = target
    A = sp.hstack([qblocks, Bm]).tocsr()
    # targets: (V(x)V E_{(ij),(kl)}) (x) V^{m-2}
    VV = np.kron(V, V)
    rest = kronpow(V, m - 2) if m > 2 else np.ones((1, 1))
    T = np.zeros((rows, d ** 4), complex)
    for k in range(d ** 2):
        for j in range(d ** 2):
            E = np.zeros((d * d, d * d)); E[k, j] = 1
            T[:, k * d * d + j] = np.kron(VV @ E, rest).ravel()
    return A, T, m


def residual(V, l, r, return_sol=False, dense=False):
    A, T, m = build(V, l, r)
    if dense:
        Ad = A.toarray()
        X, *_ = np.linalg.lstsq(Ad, T, rcond=1e-12)
        res = T - Ad @ X
    else:
        G = (A.conj().T @ A).toarray()
        w, U = np.linalg.eigh(G)
        keep = w > 1e-12 * w.max()
        Gp = (U[:, keep] / w[keep]) @ U[:, keep].conj().T
        X = Gp @ (A.conj().T @ T)
        res = T - A @ X
    rel = np.linalg.norm(res, axis=0) / np.maximum(np.linalg.norm(T, axis=0), 1e-300)
    if return_sol:
        return rel, X, A, m
    return rel


def ring_check(V, l, r, Q, hb, Ns, beta_free=True):
    """Literal check: H_L V^N vs V^N (P_N(h) + beta) on rings L = l N. Returns max relative error per N."""
    D, d = V.shape
    out = {}
    for N in Ns:
        L = l * N
        J = kronpow(V, N)                     # (2^L, d^N)
        HJ = np.zeros(J.shape, complex)
        Jt = J.reshape([2] * L + [d ** N])
        Qt = Q.reshape([2] * (2 * r))
        for i in range(L):
            idx = [(i + k) % L for k in range(r)]
            Y = np.tensordot(Qt, Jt, axes=(list(range(r, 2 * r)), idx))   # out axes: r new + remaining
            remaining = [q for q in range(L) if q not in idx]
            perm_src = idx + remaining + [L]
            # Y axes: [new idx..., remaining..., s]; reorder to qubit order
            inv = np.argsort(perm_src)
            HJ += np.transpose(Y, inv).reshape(2 ** L, d ** N)
        # parent
        P = np.zeros((d ** N, d ** N), complex)
        for k in range(N):
            # h on sites k, k+1 mod N
            ht = hb.reshape(d, d, d, d)
            I = np.eye(d ** N).reshape([d] * N + [d ** N])
            a, b = k, (k + 1) % N
            Z = np.tensordot(ht, I, axes=([2, 3], [a, b]))
            remaining = [q for q in range(N) if q not in (a, b)]
            inv = np.argsort([a, b] + remaining + [N])
            P += np.transpose(Z, inv).reshape(d ** N, d ** N)
        JP = J @ P
        # best beta
        beta = 0.0
        if beta_free:
            Rr = HJ - JP
            beta = np.vdot(J.ravel(), Rr.ravel()) / np.vdot(J.ravel(), J.ravel())
        err = np.linalg.norm(HJ - JP - beta * J) / np.linalg.norm(JP)
        out[N] = float(err)
    return out


def deficiency(V, l, r, tol=1e-8, indep=False):
    """(Frobenius rel. residual^2, number of bond directions NOT achievable = rank of residual matrix)."""
    A, T, m = build(V, l, r, indep)
    G = (A.conj().T @ A).toarray()
    w, U = np.linalg.eigh(G)
    keep = w > 1e-11 * w.max()
    Gp = (U[:, keep] / w[keep]) @ U[:, keep].conj().T
    res = T - A @ (Gp @ (A.conj().T @ T))
    s = np.linalg.svd(res, compute_uv=False)
    f = (np.linalg.norm(res) / np.linalg.norm(T)) ** 2
    return f, int((s > tol * np.linalg.norm(T) / np.sqrt(T.shape[1])).sum())
