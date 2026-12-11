#!/usr/bin/env python3
"""Alignment-overlap obstruction (README, Lemma O): if H (one-site invariant, any range) is exact on V_0 = J_0((C^d)^N)
for all bonds h, then G_i(N) = J_0^dag T^i J_0 commutes with P_N(h) for every h, 0 < i < l.
This script computes  c_i(N) = max_h |[G_i(N), P_N(h)]| / (|G_i(N)| |P_N(h)|)  for random h (G_i != 0 and c_i > 0
=> no exact compiler at ANY range for that code).  Usage: overlap.py <V.npy | rand d l seed> """
import sys
import numpy as np
from feas import kronpow


def shift(L):
    """one-qubit translation T on L qubits: (T psi)(x_0..x_{L-1}) = psi(x_{L-1}, x_0, ...)"""
    return lambda psi: np.roll(psi.reshape([2] * L + [-1]), 1, axis=list(range(L))[0:1] and None or 0)


def G_matrix(V, l, N, i):
    D, d = V.shape
    L = l * N
    J = kronpow(V, N)                               # 2^L x d^N
    Jt = J.reshape([2] * L + [d ** N])
    TJ = np.moveaxis(Jt, list(range(L)), [(q + i) % L for q in range(L)]).reshape(2 ** L, d ** N)
    return J.conj().T @ TJ


def parent(h, d, N):
    P = np.zeros((d ** N, d ** N), complex)
    ht = h.reshape(d, d, d, d)
    for k in range(N):
        I = np.eye(d ** N).reshape([d] * N + [d ** N])
        a, b = k, (k + 1) % N
        Z = np.tensordot(ht, I, axes=([2, 3], [a, b]))
        rem = [q for q in range(N) if q not in (a, b)]
        P += np.transpose(Z, np.argsort([a, b] + rem + [N])).reshape(d ** N, d ** N)
    return P


def obstruction(V, l, Ns=(3, 4), seed=0):
    rng = np.random.default_rng(seed)
    d = V.shape[1]
    out = {}
    for N in Ns:
        for i in range(1, l):
            G = G_matrix(V, l, N, i)
            gn = np.linalg.norm(G)
            c = 0.0
            for _ in range(3):
                h = rng.normal(size=(d * d, d * d)) + 1j * rng.normal(size=(d * d, d * d)); h = h + h.conj().T
                P = parent(h, d, N)
                if gn > 1e-12:
                    c = max(c, np.linalg.norm(G @ P - P @ G) / (gn * np.linalg.norm(P)))
            out[(N, i)] = (float(gn), float(c))
    return out


if __name__ == '__main__':
    if sys.argv[1] == 'rand':
        d, l, seed = map(int, sys.argv[2:5])
        rng = np.random.default_rng(seed)
        V, _ = np.linalg.qr(rng.normal(size=(2 ** l, d)) + 1j * rng.normal(size=(2 ** l, d)))
    else:
        V = np.load(sys.argv[1]); l = int(np.log2(V.shape[0]))
    for k, v in obstruction(V, l).items():
        print('N=%d i=%d  |G_i|=%.3e  rel.commutator=%.3e' % (k[0], k[1], v[0], v[1]))
