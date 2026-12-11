"""Grand canonical at the threshold mu6=-2t WITH the full alpha detuning (DERIVATION eq. 4:
d|alpha|^2 D_m + facilitated same-residue creation), N not conserved.  Real-space ED on all
of P4 (leading.py matrix, independent code) plus the derived exchange -J X.
With alpha != 0 and J=0 the kernel is vacuum + m one-particle W states (E=0, proved there).
J_c^GC(gamma, L) = smallest J with E_min < -1e-9 t, gamma = |g|/t."""
import sys, json, time
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
sys.path.insert(0, '../../qubit_resonant_liquids_20261116')
import leading
from model import params

def xmat(L, q, states, ratio=None):
    p = params(q); r = 1.0 if ratio is None else ratio
    idx = {int(s): i for i, s in enumerate(states)}
    procs = [(5, d1, d2, 1.0) for (_, d1, d2) in p['long']] + [(5, d1, d2, r) for (_, d1, d2) in p['short']]
    R, C, V = [], [], []
    for s in states:
        s = int(s); i = idx[s]; occ = [j for j in range(L) if s >> j & 1]
        for x in occ:
            for (g0, d1, d2, a) in procs:
                for (gg, e1, e2) in ((g0, d1, d2), (g0 + d2 - d1, -d1, -d2)):
                    y = (x + gg) % L
                    if not s >> y & 1 or any(s >> ((x + u) % L) & 1 for u in range(1, gg)): continue
                    s2 = s ^ (1 << x) ^ (1 << y); nx, ny = (x + e1) % L, (y + e2) % L
                    if s2 >> nx & 1 or s2 >> ny & 1 or nx == ny: continue
                    s2 |= (1 << nx) | (1 << ny)
                    if s2 in idx: R.append(idx[s2]); C.append(i); V.append(-a)
    n = len(states)
    return sparse.coo_matrix((V, (R, C)), shape=(n, n)).tocsr()

def emin(H):
    if H.shape[0] <= 4000: return np.linalg.eigvalsh(H.toarray())[0]
    return eigsh(H, k=4, which='SA', tol=1e-10, ncv=60, maxiter=200000)[0].min()

if __name__ == '__main__':
    q, L = int(sys.argv[1]), int(sys.argv[2])
    gammas = [float(x) for x in sys.argv[3].split(',')]
    p = leading.parameters(q); t = p['t']; kappa = {1: 1.0, 3: 16/3}[q]
    st = leading.basis(L, q); X = xmat(L, q, st) * t
    out = []
    for gam in gammas:
        t0 = time.time()
        alpha = gam * t / kappa
        _, H0 = leading.matrix(L, q, st, alpha=alpha)
        H0 = H0.real if np.abs(H0.imag).max() < 1e-12 else H0
        e00 = emin(H0)
        f = lambda J: emin(H0 + J * X) / t
        lo, hi = 0.0, 0.25
        while f(hi) > -1e-9:
            lo, hi = hi, 2 * hi
            if hi > 16: break
        for _ in range(25):
            mid = (lo + hi) / 2
            if f(mid) > -1e-9: lo = mid
            else: hi = mid
        r = dict(gamma=gam, alpha=alpha, E0_J0=float(e00 / t), Jc=(lo + hi) / 2, dim=len(st), sec=round(time.time() - t0, 1))
        print(r, flush=True); out.append(r)
        json.dump(out, open(f'gcalpha_q{q}_L{L}.json', 'w'), indent=1)
