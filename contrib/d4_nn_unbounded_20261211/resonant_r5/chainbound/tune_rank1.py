"""tune_rank1.py -- §3.2: tune the target K of the rank-one construction (m = 2) so that the EXACT two-site effective
bond (all orders) is the isotropic Heisenberg bond; then compare the literal L = 5 ring spectrum before/after.
What remains after tuning are the >= 3-site terms (O(eps^2) relative).  Claude Opus 5.5 for Sal Pace, 2026-12-11.
Run: python tune_rank1.py eps   (~3 min)
"""
import sys, time
import numpy as np
import scipy.sparse.linalg as sla
import rank1_universal as R
from ed_rank1 import ring  # noqa (ed_rank1 runs its own main only with argv; guarded below)

eps = float(sys.argv[1]) if len(sys.argv) > 1 else 0.3
m = 2
T = R.herm_basis(m)


def kmat(h):
    """connected coupling matrix K_{mu nu} = tr[(T_mu x T_nu) h]"""
    return np.array([[np.trace(np.kron(a, b) @ h).real for b in T] for a in T])


K = np.eye(3)
for it in range(8):
    M = R.build(m, K=K)
    lam = eps / (np.linalg.norm(M['A'], 2) * np.linalg.norm(M['B'], 2))
    He = R.heff(M, lam, 2) / lam ** 2
    Ke = kmat(He)
    dev = Ke - np.eye(3)
    print(f"iter {it}: exact 2-site connected coupling - 1: max {np.abs(dev).max():.2e}; eigenvalues of K_eff "
          f"{np.round(np.linalg.eigvalsh((Ke + Ke.T) / 2), 5)}", flush=True)
    if np.abs(dev).max() < 1e-9:
        break
    K = K - dev
np.save('tuned_K_eps%.2f.npy' % eps, K)
for label, KK in (('untuned K = 1', np.eye(3)), ('tuned K', K)):
    M = R.build(m, K=KK)
    lam = eps / (np.linalg.norm(M['A'], 2) * np.linalg.norm(M['B'], 2))
    H0 = M['H0'].copy(); H0[:m, :m] -= lam ** 2 * M['onsite2']
    H = ring(lam * np.kron(M['A'], M['B']), H0, M['n'], 5) / lam ** 2
    t0 = time.time()
    w = np.sort(sla.eigsh(H, k=8, which='SA', tol=1e-12, ncv=60, maxiter=100000, return_eigenvectors=False))
    print(f"L=5 ring, eps={eps}, {label}: (E-E0)/lam^2 = {np.round(w - w[0], 4)} ({time.time() - t0:.0f}s)", flush=True)
