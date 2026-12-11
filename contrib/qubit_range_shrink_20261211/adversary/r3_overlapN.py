"""Adversary round 3: Lemma O (loophole) at larger ring sizes N.  The loophole numerics test N = 3, 4 only, but
exactness (hence [G_i(N), P_N(h)] = 0) is required only for N >= N0, and by Lemma T, N0 = m+1 grows with the range r
(m = max(2, ceil((l-1+r)/l))).  Here: random d=3 codes (Haar isometries V: C^3 -> C^{2^l}), relative commutator
c_i(N) = max over 3 random Hermitian h of |[G_i,P]|/(|G_i||P|), for N up to 6 (l=2) / 5 (l=3).  Own code."""
import sys, itertools
import numpy as np
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)

def haar_iso(n, d):
    A = rng.normal(size=(n, d)) + 1j * rng.normal(size=(n, d)); Q, _ = np.linalg.qr(A); return Q

def Jmat(V, N):
    J = V
    for _ in range(N - 1):
        J = np.kron(J, V)
    return J

def shiftJ(J, L, i):
    """(T^i J): qubit q -> q+i mod L (T = one-qubit cyclic shift)."""
    Jt = J.reshape([2] * L + [J.shape[1]])
    return np.moveaxis(Jt, list(range(L)), [(q + i) % L for q in range(L)]).reshape(2 ** L, J.shape[1])

def ringP(h, d, N):
    P = np.zeros((d ** N, d ** N), complex)
    for k in range(N):
        k2 = (k + 1) % N
        op = np.kron(h, np.eye(d ** (N - 2))).reshape([d] * (2 * N))
        order = [k, k2] + [x for x in range(N) if x not in (k, k2)]
        inv = list(np.argsort(order))
        P += op.transpose(inv + [N + x for x in inv]).reshape(d ** N, d ** N)
    return P

d = 3
for l, Ns in ((2, (3, 4, 5, 6)), (3, (3, 4, 5))):
    for code in range(2):
        V = haar_iso(2 ** l, d)
        row = []
        for N in Ns:
            L = l * N; J = Jmat(V, N)
            hs = [(lambda A: A + A.conj().T)(rng.normal(size=(d*d, d*d)) + 1j*rng.normal(size=(d*d, d*d))) for _ in range(3)]
            Ps = [ringP(h, d, N) for h in hs]
            for i in range(1, l):
                G = J.conj().T @ shiftJ(J, L, i)
                c = max(np.linalg.norm(G @ P - P @ G) / (np.linalg.norm(G) * np.linalg.norm(P)) for P in Ps)
                row.append('N=%d i=%d |G|=%.3g c=%.3g' % (N, i, np.linalg.norm(G), c))
        print('d=3 l=%d random code %d:' % (l, code), '; '.join(row), flush=True)
