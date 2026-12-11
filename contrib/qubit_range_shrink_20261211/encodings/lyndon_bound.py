#!/usr/bin/env python3
"""Numerical checks of the 'quantum Lyndon bound' (README, Theorem A).

Setting: legal sector of alignment 0 on a ring of L = l*N qubits is V0 = C^{(x)N}, C a d-dim subspace of
(C^2)^{(x)l} (arbitrary, possibly entangled). Alignment i sector is T^i V0. Theorem A: if T^i V0 is orthogonal to V0
for all 0<i<l and all N >= N0, then d <= Lyn(l) = number of binary Lyndon words of length l.

This script
 1. checks the transfer-matrix identity ||V0^dag T^i V0||_F^2 = Tr(E_i^N) against a literal ring computation;
 2. evaluates the existing gated designs (designs.json) -> all E_i nilpotent (spectral radius 0);
 3. minimises sum_i Tr(E_i^n)^(1/n) over the Grassmannian (random restarts) for d = Lyn(l) and d = Lyn(l)+1,
    l = 3,4 (l=5 with --l5, slow): the objective reaches ~0 at d=Lyn(l) and stays bounded
    away from 0 at d=Lyn(l)+1, consistent with the theorem;
 4. checks the momentum-sector dimensions of the l-qubit cyclic shift against Lyn(l).
Run from repo root:  python3 contrib/qubit_range_shrink_20261211/encodings/lyndon_bound.py  (about 2-4 min, 1 core)
"""
import itertools, json, sys, time
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(12345)
HERE = 'contrib/qubit_range_shrink_20261211/encodings/'


def lyndon(l):
    # number of binary Lyndon words of length l = (1/l) sum_{e|l} mu(e) 2^{l/e}
    def mu(n):
        r, p, m = 1, 2, n
        while p * p <= m:
            if m % p == 0:
                m //= p
                if m % p == 0:
                    return 0
                r = -r
            p += 1
        return -r if m > 1 else r
    return sum(mu(e) * 2 ** (l // e) for e in range(1, l + 1) if l % e == 0) // l


def rot_perm(L, i):
    """permutation of basis states for the cyclic shift by i qubits (qubit 0 = most significant bit).
    (T^i psi)(x) = psi(x rotated); returns array p with (T^i psi)[x] = psi[p[x]]."""
    x = np.arange(2 ** L)
    bits = (x[:, None] >> (L - 1 - np.arange(L))[None, :]) & 1
    rb = np.roll(bits, i, axis=1)
    return (rb * (1 << (L - 1 - np.arange(L)))[None, :]).sum(1)


def literal_F(V, l, N, i):
    V0 = V
    for _ in range(N - 1):
        V0 = np.kron(V0, V)
    p = rot_perm(l * N, i)
    TV0 = V0[p, :]
    return np.linalg.norm(V0.conj().T @ TV0) ** 2


def Kten(V, l, i):
    d = V.shape[1]
    A = V.reshape(2 ** i, 2 ** (l - i), d)        # (alpha, y, c)
    B = V.reshape(2 ** (l - i), 2 ** i, d)        # (y, beta, c')
    return np.einsum('ayc,ybe->ceab', A.conj(), B)  # K[c,c',alpha,beta]


def Emat(V, l, i):
    K = Kten(V, l, i)
    q = 2 ** i
    K2 = K.reshape(-1, q, q)
    return np.einsum('kab,kcd->acbd', K2, K2.conj()).reshape(q * q, q * q)


def transfer_F(V, l, N, i):
    E = Emat(V, l, i)
    return np.trace(np.linalg.matrix_power(E, N)).real


def orth(X):
    q, _ = np.linalg.qr(X)
    return q


def objective(x, l, d, n):
    X = (x[:2 ** l * d] + 1j * x[2 ** l * d:]).reshape(2 ** l, d)
    V = orth(X)
    s = 0.0
    for i in range(1, l):
        E = Emat(V, l, i)
        t = max(np.trace(np.linalg.matrix_power(E, n)).real, 0.0)
        s += t ** (1.0 / n)
    return s


def spec_radii(V, l):
    return [float(max(abs(np.linalg.eigvals(Emat(V, l, i))))) for i in range(1, l)]


def momentum_dims(l):
    R = np.zeros((2 ** l, 2 ** l))
    p = rot_perm(l, 1)
    R[np.arange(2 ** l), p] = 1
    ev = np.linalg.eigvals(R)
    ks = np.round(np.angle(ev) / (2 * np.pi / l)).astype(int) % l
    return [int((ks == k).sum()) for k in range(l)]


def main():
    out = {}
    # 1. identity check
    errs = []
    for (l, d, N) in [(3, 2, 2), (3, 2, 3), (4, 3, 2), (4, 3, 3), (3, 3, 4)]:
        V = orth(rng.normal(size=(2 ** l, d)) + 1j * rng.normal(size=(2 ** l, d)))
        for i in range(1, l):
            a, b = literal_F(V, l, N, i), transfer_F(V, l, N, i)
            errs.append(abs(a - b))
    out['transfer_identity_max_err'] = max(errs)
    print('transfer identity max err', max(errs))
    # 4. momentum sectors
    out['momentum'] = {l: {'dims': momentum_dims(l), 'lyndon': lyndon(l)} for l in range(2, 9)}
    for l in range(2, 9):
        print('l', l, 'momentum dims', out['momentum'][l]['dims'], 'Lyndon', lyndon(l))
    # 2. designs
    des = json.load(open('contrib/qubit_range3_20261210/compiler/designs.json'))
    res = []
    for e in des:
        l = e['word_length']
        if e['words']:
            words = e['words']
        elif e.get('pattern'):
            pat = e['pattern'][:l]
            words = []
            for x in e['alphabet']:
                w, k = '', 0
                for s in pat:
                    if isinstance(s, str):
                        w += x[int(s.split('.')[1])]
                    else:
                        w += str(s)
                words.append(w)
        else:
            continue
        V = np.zeros((2 ** l, len(words)))
        for c, w in enumerate(words):
            V[int(w, 2), c] = 1
        rr = spec_radii(V, l)
        res.append({'d': e['d'], 'l': l, 'words': words, 'spec_radii': rr, 'lyndon': lyndon(l)})
        print('design d=%d l=%d words=%s rho=%s Lyn=%d' % (e['d'], l, words, rr, lyndon(l)))
    out['designs'] = res
    # 3. optimisation
    opt = []
    cases = [(3, 2, 6), (3, 3, 6), (4, 3, 8), (4, 4, 8)]
    if '--l5' in sys.argv:  # slow (numerical gradients): tens of minutes
        cases += [(5, 6, 8), (5, 7, 8)]
    for (l, d, n) in cases:
        best = None
        restarts = 10 if l <= 3 else (20 if l == 4 else 3)
        t0 = time.time()
        for rs in range(restarts):
            x0 = rng.normal(size=2 * 2 ** l * d)
            r = minimize(objective, x0, args=(l, d, n), method='L-BFGS-B', options={'maxiter': 2000})
            if best is None or r.fun < best[0]:
                best = (r.fun, r.x)
        X = (best[1][:2 ** l * d] + 1j * best[1][2 ** l * d:]).reshape(2 ** l, d)
        rr = spec_radii(orth(X), l)
        rec = {'l': l, 'd': d, 'lyndon': lyndon(l), 'n': n, 'restarts': restarts, 'min_objective': float(best[0]),
               'spec_radii_at_min': rr, 'secs': round(time.time() - t0, 1)}
        print(rec)
        opt.append(rec)
    out['optimisation'] = opt
    json.dump(out, open(HERE + 'lyndon_bound.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
