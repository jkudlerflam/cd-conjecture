"""Label-sector compressibility and twist stiffness at fixed N, and implied label-mode velocities.
Label directions u_k = e_0 - e_k (k = 1..m-1). A_N = (1/2) d^2E/dn_k dn_l along c0 + sum n_k u_k (fixed N);
A_phi = (1/2) d^2E/dth_k dth_l for species twists phi = sum th_k u_k, converted to the dual basis.
One Luttinger mode: E = A_N dn^2 + A_phi th^2 with A_N A_phi = v^2/(4L^2), so v_i = 2L sqrt(eig(A_N A_phi_dual)).
Gapless label mode: v and both A's ~ 1/L; locked/ordered label: A_phi -> 0 exponentially in L.
usage: python3 stiffness.py m L 'content e.g. 2222' 'json pars (units of t)' [dphi]"""
import sys, json, numpy as np
from scipy.sparse.linalg import eigsh
from lad import Model, params
m, L = int(sys.argv[1]), int(sys.argv[2]); c0 = np.array([int(ch) for ch in sys.argv[3]]); pars = json.loads(sys.argv[4])
dphi = float(sys.argv[5]) if len(sys.argv) > 5 else 0.1
t = params(m)['t']
kw = {k: (v * t if k in ('tau', 'W', 'Vp', 'Vm', 'X', 'lam_like', 'lam_un') else v) for k, v in pars.items()}
M = Model(m, L, **kw)
cache = {}
def E(c, phi=None):
    key = (tuple(int(x) for x in c), None if phi is None else tuple(np.round(phi, 12)))
    if key not in cache:
        H = M.H(key[0], 0, phi); n = H.shape[0]
        cache[key] = (np.linalg.eigvalsh(H.toarray())[0] if n < 2500 else
                      eigsh(H, k=1, which='SA', ncv=40, tol=1e-12)[0][0])
    return cache[key]
U = [np.eye(m, dtype=int)[0] - np.eye(m, dtype=int)[k] for k in range(1, m)]
K = m - 1
E0 = E(c0); AN = np.zeros((K, K)); AP = np.zeros((K, K))
for k in range(K):
    for l in range(k, K):
        uk, ul = U[k], U[l]; pk, pl = uk * dphi, ul * dphi
        if k == l:
            AN[k, k] = (E(c0 + uk) + E(c0 - uk) - 2 * E0) / 2
            AP[k, k] = (E(c0, pk) + E(c0, -pk) - 2 * E0) / (2 * dphi ** 2)
        else:
            AN[k, l] = AN[l, k] = (E(c0 + uk + ul) - E(c0 + uk - ul) - E(c0 - uk + ul) + E(c0 - uk - ul)) / 8
            AP[k, l] = AP[l, k] = (E(c0, pk + pl) - E(c0, pk - pl) - E(c0, -pk + pl) + E(c0, -pk - pl)) / (8 * dphi ** 2)
g = np.array([[u @ w for w in U] for u in U], float)
gi = np.linalg.inv(g)
APd = gi @ AP @ gi
np.set_printoptions(precision=5, suppress=True)
print('m', m, 'L', L, 'content', c0, 'pars', pars, 'E0/t %.6f' % (E0 / t))
print(' label compressibility A_N eig (units t):', np.linalg.eigvalsh(AN) / t, ' x L:', L * np.linalg.eigvalsh(AN) / t)
print(' label twist A_phi eig (units t):', np.linalg.eigvalsh(AP) / t, ' x L:', L * np.linalg.eigvalsh(AP) / t)
ev = np.sort(np.linalg.eigvals(AN @ APd).real)
print(' label velocities 2L sqrt(eig) (sites*t):', 2 * L * np.sqrt(np.abs(ev)) / t, 'signs', np.sign(ev), flush=True)
