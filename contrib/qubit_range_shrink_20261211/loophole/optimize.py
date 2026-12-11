#!/usr/bin/env python3
"""Minimise the exactness residual over the code space C = span(V) (Grassmannian), variable projection.

f(V) = sum_h min_{Q,B} |Y(Q) - B(x)V + V(x)B - (V(x)V h)(x)V^{m-2}|^2 / sum_h |target_h|^2 , h over the d^4 matrix units.
Gradient by the envelope theorem (Q,B at their least-squares optimum), projected to the Grassmannian tangent space,
retraction by QR.  Usage: python3 optimize.py d l r seed iters [init]   init in {rand, cls:<w1,w2,..>}
"""
import sys, time, json
import numpy as np
import scipy.linalg as sla
from feas import build, kronpow


LAM = 0.0   # Tikhonov weight on |(Q,B)|^2 (set by --lam); penalises solutions whose norm diverges


def solve(V, l, r):
    A, T, m = build(V, l, r)
    Ad = A.toarray()
    if LAM > 0:
        Aa = np.vstack([Ad, np.sqrt(LAM) * np.eye(Ad.shape[1])])
        Ta = np.vstack([T, np.zeros((Ad.shape[1], T.shape[1]))])
        X, _, rank, _ = sla.lstsq(Aa, Ta, lapack_driver='gelsy', cond=1e-12)
        R = T - Ad @ X
        return X, R, T, m, rank
    X, _, rank, _ = sla.lstsq(Ad, T, lapack_driver='gelsy', cond=1e-10)
    R = T - Ad @ X
    return X, R, T, m, rank


def fval(X, R, T):
    return (np.linalg.norm(R) ** 2 + LAM * np.linalg.norm(X) ** 2) / np.linalg.norm(T) ** 2


def grad(V, l, r, X, R, m):
    """dF/dconj(V) of sum_h |M_h|^2 with M_h = Y(Q_h) - B_h(x)V + V(x)B_h - target_h; R = -M (residual T - A X)."""
    D, d = V.shape
    nq = 4 ** r
    n = m * l
    nh = X.shape[1]
    M = -R                                     # rows (x, s) ; x in D^m, s in d^m
    Mt = M.reshape(D ** m, d ** m, nh)
    G = np.zeros_like(V, dtype=complex)
    Vc = V.conj()
    # term 1: Kfull V^{m}, Kfull = sum_p Q_p (x) 1 ; Z = Kfull^dag M
    for h in range(nh):
        Q = X[:nq, h].reshape(2 ** r, 2 ** r)
        Z = np.zeros((D ** m, d ** m), complex)
        Mh = Mt[:, :, h]
        for p in range(l):
            T = Mh.reshape(2 ** p, 2 ** r, 2 ** (n - p - r), d ** m)
            Z += np.einsum('ba,LbRs->LaRs', Q.conj(), T).reshape(D ** m, d ** m)   # Q^dag
        # target term: M includes -(V^m)(h (x) 1): Z_t = -M (h^dag (x) 1)
        hm = np.zeros(d ** 4, complex); hm[h] = 1; hm = hm.reshape(d * d, d * d)
        Ht = np.kron(hm, np.eye(d ** (m - 2))) if m > 2 else hm
        Z -= Mh @ Ht.conj().T
        Zt = Z.reshape([D] * m + [d] * m)
        for k in range(m):
            t = Zt
            # contract all slots j != k with conj(V)
            idx_x = list(range(m)); idx_s = list(range(m, 2 * m))
            ops = [t, idx_x + idx_s]
            for j in range(m):
                if j != k:
                    ops += [Vc, [j, m + j]]
            G += np.einsum(*ops, [k, m + k])
        # B terms
        B = X[nq:, h].reshape(2 ** (l * (m - 1)), d ** (m - 1))
        Mr = Mh.reshape(2 ** (l * (m - 1)), D, d ** (m - 1), d)
        G += -np.einsum('aXbs,ab->Xs', Mr, B.conj())
        Ml = Mh.reshape(D, 2 ** (l * (m - 1)), d, d ** (m - 1))
        G += np.einsum('Xasb,ab->Xs', Ml, B.conj())
    return G


def run(d, l, r, seed, iters, init='rand', log=None):
    rng = np.random.default_rng(seed)
    D = 2 ** l
    if init.startswith('cls:'):
        words = init[4:].split(',')
        W = np.zeros((D, d), complex)
        for j, w in enumerate(words):
            W[int(w, 2), j] = 1
        W += 0.05 * (rng.normal(size=(D, d)) + 1j * rng.normal(size=(D, d)))
    else:
        W = rng.normal(size=(D, d)) + 1j * rng.normal(size=(D, d))
    V, _ = np.linalg.qr(W)
    eta = 0.5
    X, R, T, m, rank = solve(V, l, r)
    f = fval(X, R, T)
    hist = [f]
    t0 = time.time()
    for it in range(iters):
        G = grad(V, l, r, X, R, m) / np.linalg.norm(T) ** 2
        G = G - V @ (V.conj().T @ G)           # Grassmann tangent
        gn = np.linalg.norm(G)
        if gn < 1e-14:
            break
        while True:
            Vn, _ = np.linalg.qr(V - eta * G)
            Xn, Rn, Tn, _, rk = solve(Vn, l, r)
            fn = fval(Xn, Rn, Tn)
            if fn < f or eta < 1e-8:
                break
            eta *= 0.5
        if fn >= f:
            break
        V, X, R, f, rank = Vn, Xn, Rn, fn, rk
        eta *= 1.5
        hist.append(f)
        if log and it % 10 == 0:
            print(f'  it {it} f={f:.3e} |g|={gn:.2e} eta={eta:.2e} rank={rank} t={time.time()-t0:.0f}s', file=log, flush=True)
        if f < 1e-24:
            break
    return V, f, hist


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    for a in sys.argv[1:]:
        if a.startswith('--lam='):
            LAM = float(a[6:])
    d, l, r, seed, iters = map(int, args[:5])
    init = args[5] if len(args) > 5 else 'rand'
    V, f, hist = run(d, l, r, seed, iters, init, log=sys.stdout)
    X, R, T, m, rank = solve(V, l, r)
    res = float(np.linalg.norm(R) ** 2 / np.linalg.norm(T) ** 2)
    print(json.dumps({'d': d, 'l': l, 'r': r, 'seed': seed, 'init': init, 'lam': LAM, 'f_final': f, 'f_init': hist[0],
                      'res_final': res, 'normX_max': float(np.linalg.norm(X, axis=0).max()), 'iters': len(hist)}))
    np.save(f'logs/V_d{d}_l{l}_r{r}_s{seed}_lam{LAM:g}.npy', V)
