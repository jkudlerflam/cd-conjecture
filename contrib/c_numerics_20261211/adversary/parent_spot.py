"""Adversary spot check of qubit/ item A: parent ring spectrum of the literal bond at the compiled
controls, own construction from bond.py. Counts parent levels below E0+K (compiled: 8x these)."""
import sys, numpy as np
sys.path.insert(0, '../../d8_wall_band_20261204'); import bond as B
t = 0.5
h = B.full_bond(1/8, 16, t, t**5, 20, a=4)
lmax = np.linalg.eigvalsh(h).max(); print('lambda_max', lmax)
hs = h - lmax*np.eye(64)
for N in (2, 3, 4):
    d = 8**N; H = np.zeros((d, d))
    for i in range(N):
        j = (i+1) % N
        # bond acting on sites i,j (ring)
        op = hs.reshape(8, 8, 8, 8)
        T = np.zeros((8,)*(2*N))
        Hl = np.einsum(op, [0, 1, 2, 3], np.eye(8**(N-2)).reshape([8]*(2*(N-2))) if N > 2 else 1.0,
                       list(range(4, 4+2*(N-2))) if N > 2 else [], ) if False else None
        # build by permuting: H += P (hs ⊗ I) P^T
        full = np.kron(hs, np.eye(8**(N-2))) if N > 2 else hs.copy()
        perm = [i, j] + [k for k in range(N) if k not in (i, j)]
        full = full.reshape([8]*(2*N))
        inv = np.argsort(perm)
        full = full.transpose(list(inv) + [N+x for x in inv]).reshape(d, d)
        H += full
    ev = np.linalg.eigvalsh(H)
    print(N, 'E0', ev[0], 'levels below E0+1:', int((ev < ev[0]+1-1e-9).sum()), ' below E0+1/4:', int((ev < ev[0]+0.25-1e-9).sum()))
