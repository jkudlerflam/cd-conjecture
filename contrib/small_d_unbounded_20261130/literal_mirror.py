"""Diagnosis of the literal seven-state bond (the campaign's d=7 bond), floats.
Its leading transfer is  T_ij = -2 U_i^T R V_j  with both carriers born at the SAME junction
(left carrier at the right end of its cell, right carrier at the left end).  In the time domain
T_ij = -<phi_(n-i), phi_j>, the Gram matrix of loop functions read off in mirror order.
For a range of cell sizes n and carrier masses this script records
  * the signature of the symmetric part of T (balanced: no spectral flow at M=0),
  * the singular values of T (fast decay: few channels),
  * the largest number of Fermi points found with a uniform chemical potential only.
Run:  python3 literal_mirror.py   (writes certificates/literal_mirror.json)"""
import numpy as np, json
def T_literal(n, a, w=1.0):
    m = n + 1
    H = a*np.eye(m) - w*(np.eye(m, k=1) + np.eye(m, k=-1))
    eps, phi = np.linalg.eigh(H); den = 1.0/(eps[:, None] + eps[None, :])
    A = np.einsum('a,ia,ab->bi', phi[n, :], phi, den)
    B = np.einsum('d,jd,cd->cj', phi[0, :], phi, den)
    T = -2*np.einsum('bi,ic,c,b,jb,cj,bc->ij', A, phi, phi[n, :], phi[0, :], phi, B, den, optimize=True)
    return T[:n, :n]
def fermi_points(T, mu, nk=1501):
    n = T.shape[0]; ks = np.linspace(0, np.pi, nk); prev = None; cnt = 0
    for k in ks:
        N = int((np.linalg.eigvalsh(mu*np.eye(n) + np.exp(1j*k)*T + np.exp(-1j*k)*T.T) > 0).sum())
        if prev is not None: cnt += abs(N - prev)
        prev = N
    return 2*cnt
if __name__ == "__main__":
    rows = []
    for n in (4, 6, 8, 10, 12, 16):
        gap = 2*(np.cos(np.pi/(n+2)) - np.cos(2*np.pi/(n+2)))
        for delta in (0.03, 0.3, 1.0, 3.0, 10.0):
            a = 2*np.cos(np.pi/(n+2)) + delta*gap
            T = T_literal(n, a); T = T/np.abs(T).max()
            es = np.linalg.eigvalsh((T + T.T)/2); sv = np.linalg.svd(T, compute_uv=False)
            tol = 1e-12*abs(es).max()
            best = 0
            for mu in np.concatenate([np.logspace(-7, 0.5, 46), -np.logspace(-7, 0.5, 46)]):
                best = max(best, fermi_points(T, mu))
            rows.append(dict(n=n, gap_over_level_spacing=delta, signature=[int((es > tol).sum()), int((es < -tol).sum())],
                             singular_values_over_largest=[float(x) for x in (sv[:5]/sv[0])], max_fermi_points_uniform_mu=int(best)))
            print(rows[-1])
    json.dump(rows, open('certificates/literal_mirror.json', 'w'), indent=1)
