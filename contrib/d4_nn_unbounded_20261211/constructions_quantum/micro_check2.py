"""Exact-in-legs check of the ladder leading model.

Diagonalize each literal leg parent ring exactly (dense), keep its |ker-manifold| lowest states (those that
flow to the leading-model manifold), and form the ladder Hamiltonian in the product of the two leg low spaces:
H = E_A + E_B + r^6 * P (tau R - mu N) P. Corrections from leaving that space are O(r^12 / r^2).
Compare its spectrum / r^6 with the leading ladder model. Also compare the few lowest levels with sparse ED of
the full literal ladder (16 qubits) at L=8.
"""
import sys, numpy as np
from scipy.sparse.linalg import eigsh
from micro_check import ladder_micro, two_site
from ladder_eff import ladder_H, leg, compositions, LD

L = int(sys.argv[1]); tau = float(sys.argv[2]); mu = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
q = 1
ls = leg(L, q); kleg = len(ls[0])
eff = []
for N in range(0, 2 * (L // 4) + 1):
    for c in compositions(N, 4):
        B, H = ladder_H(L, q, c, tau, mu=mu, legstates=ls)
        if B: eff += list(np.linalg.eigvalsh(H.toarray()))
eff = np.sort(eff)
n = np.zeros((2, 2)); n[1, 1] = 1
sp = np.array([[0, 0], [1, 0.]])  # |1><0|
def site_op(o, j):
    M = np.array([[1.]])
    for jj in range(L - 1, -1, -1):
        M = np.kron(M, o if jj == j else np.eye(2))
    return M
for r in (0.12, 0.06, 0.03):
    Hl = ladder_micro(L, r, q, 0, legs=1).toarray().real
    w, V = np.linalg.eigh(Hl)
    EA = w[:kleg]; VA = V[:, :kleg]
    print('r', r, 'leg gap ratio (E_k/E_{k+1})', w[kleg - 1] / w[kleg])
    Hp = np.kron(np.diag(EA), np.eye(kleg)) + np.kron(np.eye(kleg), np.diag(EA))
    Rt = np.zeros((kleg ** 2, kleg ** 2)); Nt = np.zeros_like(Rt)
    for x in range(L):
        a_p = VA.T @ site_op(sp, x) @ VA; a_m = a_p.T; a_n = VA.T @ site_op(n, x) @ VA
        Rt += np.kron(a_p, a_m) + np.kron(a_m, a_p)
        Nt += np.kron(a_n, np.eye(kleg)) + np.kron(np.eye(kleg), a_n)
    H = Hp + r ** 6 * (tau * Rt - mu * Nt)
    ev = np.sort(np.linalg.eigvalsh(H))
    print('   max|E/r^6 - eff| over', len(eff), 'levels:', np.abs(ev / r ** 6 - eff).max())
    if L == 8 and r == 0.12 and len(sys.argv) > 4:
        Hm = ladder_micro(L, r, q, tau, mu=mu)
        low = np.sort(eigsh(Hm, k=6, which='SA', tol=1e-13)[0])
        print('   full 16-qubit ED lowest/r^6', np.round(low / r ** 6, 5), ' leg-product', np.round(ev[:6] / r ** 6, 5))
print('eff lowest', np.round(eff[:8], 5))
