"""Literal zig-zag qubit chain vs its leading model.

Usage: python3 check_zigzag.py L tauR tauD [mu W] [--full]
  L rungs = 2L qubits; tauD = tauR is the one-site-invariant range-3 chain; tauD = 0 the period-2 residue ladder.
  W is used on rungs and (scaled by tauD/tauR presence) on diagonals: W_D = W if tauD != 0 else 0.

(1) Leg-product check: diagonalize each literal leg ring (L qubits, sum_x P(x,x+1)) exactly, keep the
    lowest |leading leg basis| states, compress r^6 [tauR R + tauD D - mu N + W ...] into the product space and
    compare all levels / r^6 with the leading model (zz.eff_zigzag). Error should fall like r (O(r^7)/r^6).
(2) --full: sparse ED of the literal 2L-qubit ring from candidates.r2_qubit_residue_zigzag.qubit_terms, lowest
    levels / r^6 vs the leading model.
"""
import sys
import numpy as np
from scipy.sparse.linalg import eigsh
from zz import ring_H, eff_zigzag, leg, ZZ

args = [a for a in sys.argv[1:] if not a.startswith('--')]
L = int(args[0]); tR = float(args[1]); tD = float(args[2])
mu = float(args[3]) if len(args) > 3 else 0.0
W = float(args[4]) if len(args) > 4 else 0.0
WD = W if tD != 0 else 0.0
q, m = 1, 4
ls = leg(L, q); kleg = len(ls[0])
B, He = eff_zigzag(L, q, tR, tD, mu, W, WD, legstates=ls)
eff = np.sort(np.linalg.eigvalsh(He.toarray()))
print(f'L={L} rungs, tauR={tR}, tauD={tD}, mu={mu}, W={W}; leading-model dimension {len(eff)}')
sp = np.array([[0, 0], [1, 0.]]); nn = np.diag([0., 1.])


def site(o, j):
    M = np.array([[1.]])
    for jj in range(L - 1, -1, -1):
        M = np.kron(M, o if jj == j else np.eye(2))
    return M


for r in (0.12, 0.06, 0.03):
    P = ZZ.parent(m, r)
    Hl = ring_H(L, [(1.0, (x, (x + 1) % L), P) for x in range(L)]).toarray()
    w, V = np.linalg.eigh(Hl)
    EA = w[:kleg]; VA = V[:, :kleg]
    ap = [VA.T @ site(sp, x) @ VA for x in range(L)]
    an = [VA.T @ site(nn, x) @ VA for x in range(L)]
    I = np.eye(kleg)
    H = np.kron(np.diag(EA), I) + np.kron(I, np.diag(EA))
    V6 = np.zeros_like(H)
    for x in range(L):
        y = (x + 1) % L
        V6 += tR * (np.kron(ap[x], ap[x].T) + np.kron(ap[x].T, ap[x]))       # rung A_x <-> B_x
        V6 += tD * (np.kron(ap[y], ap[x].T) + np.kron(ap[y].T, ap[x]))       # diagonal B_x <-> A_{x+1}
        V6 += -mu * (np.kron(an[x], I) + np.kron(I, an[x])) + W * np.kron(an[x], an[x]) + WD * np.kron(an[y], an[x])
    ev = np.sort(np.linalg.eigvalsh(H + r ** 6 * V6))
    print(f'  r={r}: leg gap ratio {w[kleg-1]/w[kleg]:.2e}; max|E/r^6 - eff| over {len(eff)} levels: '
          f'{np.abs(ev / r**6 - eff).max():.4f}')
    if '--full' in sys.argv:
        Hf = ring_H(2 * L, ZZ.qubit_terms(2 * L, m=m, r=r, tau=tR, mu=mu, W=W,
                                         variant='onesite' if tD else 'period2'))
        low = np.linalg.eigvalsh(Hf.toarray())[:8]   # dense: use L <= 6
        print('   full', 2 * L, 'qubit ED lowest/r^6:', np.round(low / r ** 6, 4))
        print('   leg-product            :', np.round(ev[:8] / r ** 6, 4))
print('leading model lowest:', np.round(eff[:8], 4))
