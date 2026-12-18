#!/usr/bin/env python3
"""Cell selection for the 13-letter bond: run-unit energies, as in ../routeA_demonstrator/selector.py.

Run unit R_k (k >= 1 P letters between two B's) on (B_left logical, P_1..P_k, B_right logical):
  H_R(P_1 ; B_left) + lam sum_i V(x_i, x_i+1) + H_L(P_k ; B_right).
H >= sum_B (-mu) + sum_runs e_k exactly (e_k = min spec R_k). This lower bound
per site is a weighted average of u_k = (-mu + e_k)/(k + 1) (u_0 = -mu + K for a BB bond).
Tail k >= 3: R_k >= f_R + f_L + v_min lam (k - 3), where f_s is the minimum
of an endpoint check with its first port bond. The endpoints are inequivalent.
This numerical diagnostic alone cannot show selection. For the full proof see
../port_selector_20261218/. Updated by Codex GPT-6, 2026-12-18.
Claude (Opus 5.5), 2026-10-28.
"""
import argparse, json
import numpy as np
import scipy.sparse as sps
from scipy.sparse.linalg import eigsh
import cell2 as C


def kron_list(ops):
    out = sps.identity(1, format='csr', dtype=complex)
    for o in ops:
        out = sps.kron(out, sps.csr_matrix(o), format='csr')
    return out


def run_operator(k, lam, par, with_left=True, with_right=True):
    """Factors: [B_left (4)] + [P (9)] * k + [B_right (4)]."""
    dims = [4] + [9] * k + [4]
    HL = C.h_pair('L', par['DN'], par['DC'], par['kap'], par['sg'], par['DCd'])     # (P, B)
    HR = C.h_pair('R', par['DN'], par['DC'], par['kap'], par['sg'], par['DCd'])     # (P, B)
    HRp = HR.reshape(9, 4, 9, 4).transpose(1, 0, 3, 2).reshape(36, 36)              # (B, P)
    V = np.einsum('acbd,ef,gh->aecgbfdh', (lam * C.port_V(par['Jp'], par['Jz'])).reshape(3, 3, 3, 3),
                  np.eye(3), np.eye(3)).reshape(81, 81)
    n = len(dims)
    H = sps.csr_matrix((int(np.prod(dims)),) * 2, dtype=complex)

    def two(op, i):          # op on factors (i, i+1)
        left = int(np.prod(dims[:i])); right = int(np.prod(dims[i + 2:]))
        return sps.kron(sps.kron(sps.identity(left), sps.csr_matrix(op)), sps.identity(right), format='csr')
    if with_left:
        H = H + two(HRp, 0)
    for i in range(1, k):
        H = H + two(V, i)
    if with_right:
        H = H + two(HL, k)
    return H


def lowest(H):
    if H.shape[0] <= 3000:
        return float(np.linalg.eigvalsh(H.toarray())[0])
    rng = np.random.default_rng(20261218)
    e, vec = eigsh(H, k=1, which='SA', tol=1e-11, v0=rng.normal(size=H.shape[0]))
    assert np.linalg.norm(H @ vec[:, 0] - e[0]*vec[:, 0]) < 1e-9
    return float(e[0])


def run_minimum(k, lam, par):
    if lam == 0 and k >= 2:
        # Positive checks on distinct Bell states at the two ends. The
        # highly degenerate nullspace can be missed by a Krylov solve.
        return 0.0
    H = run_operator(k, lam, par)
    if k > 2:
        # Interior y registers are exact spectators.
        idx = np.arange(H.shape[0]).reshape([4] + [9]*k + [4])
        active = idx[(slice(None),)*2 + (slice(None, None, 3),)*(k-2)].ravel()
        H = H[active][:, active]
    return lowest(H)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--mu', type=float, default=1.2)
    ap.add_argument('--K', type=float, default=3.0)
    ap.add_argument('--lams', type=float, nargs='+', default=[0.0, 0.1, 0.15, 0.2])
    ap.add_argument('--kmax', type=int, default=4)
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    if a.kmax < 2 or min(a.lams) < 0:
        ap.error('require kmax >= 2 and nonnegative lambdas')
    import effective2 as E
    par = dict(E.DEFAULT)
    vmin = float(np.linalg.eigvalsh(C.port_V(par['Jp'], par['Jz']))[0])
    print('frustrated shared port eps =', lowest(run_operator(1, 0.0, par)), ' min spec V =', vmin)
    res = {}
    for lam in a.lams:
        e = {k: run_minimum(k, lam, par) for k in range(1, a.kmax + 1)}
        f = lowest(run_operator(2, lam, par, with_right=False)) if lam else 0.0
        f_left = lowest(run_operator(2, lam, par, with_left=False)) if lam else 0.0
        u = {'0': -a.mu + a.K}
        u.update({str(k): (-a.mu + e[k]) / (k + 1) for k in e})
        k = a.kmax + 1
        u['tail'] = min((-a.mu + f + f_left + vmin*lam*(k-3))/(k+1), vmin*lam)
        m = {k: v - u['2'] for k, v in u.items() if k != '2'}
        print(f'lam={lam}: e_k={ {k: round(v, 5) for k, v in e.items()} }  f_R={f:.5f} f_L={f_left:.5f}')
        print('   u_k =', {k: round(v, 5) for k, v in u.items()}, ' min margin', round(min(m.values()), 5), 'at', min(m, key=m.get))
        res[str(lam)] = dict(e=e, f=f, f_left=f_left, u=u, margins=m)
    if a.out:
        json.dump(dict(args=vars(a), par={k: list(v) if isinstance(v, tuple) else v for k, v in par.items()}, vmin=vmin, res=res),
                  open(a.out, 'w'), indent=1)
