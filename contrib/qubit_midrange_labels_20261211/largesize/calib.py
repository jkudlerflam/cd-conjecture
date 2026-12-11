"""Central-charge calibration with the same DMRG engine/parameters: k decoupled hard-core-boson XX chains interleaved
(hops by k on an open chain of L sites, = k free-fermion chains, c = k exactly), N particles total
(N/k per chain). Exact S(l) from free-fermion correlation matrices for comparison.
usage: python calib.py k L N chis -> runs/calib_k{k}_L{L}_N{N}.json"""
import sys, json, time, os
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np, logging, warnings
logging.getLogger('tenpy').setLevel(logging.ERROR); warnings.filterwarnings('ignore')
from tenpy.networks.site import SpinHalfSite
from tenpy.networks.mps import MPS
from tenpy.models.lattice import Chain
from tenpy.models.model import CouplingModel, MPOModel
from tenpy.algorithms import dmrg

def exact_S(k, L, N):
    """sum over interleaved chains of free-fermion OBC entanglement at every cut l (sites 0..l-1 | l..)."""
    Lc = L // k; n = N // k
    h = -(np.eye(Lc, k=1) + np.eye(Lc, k=-1)); w, v = np.linalg.eigh(h)
    C = v[:, :n] @ v[:, :n].T
    def S_chain(lc):
        if lc == 0 or lc == Lc: return 0.
        e = np.clip(np.linalg.eigvalsh(C[:lc, :lc]), 1e-15, 1 - 1e-15)
        return float(-(e * np.log(e) + (1 - e) * np.log(1 - e)).sum())
    out = []
    for l in range(1, L):
        out.append(sum(S_chain(len(range(f, l, k))) for f in range(k)))
    return out, float(2 * w[:n].sum() * k / 2)   # energy per hop normalisation: -sum b+b - h.c.

if __name__ == '__main__':
    k, L, N = map(int, sys.argv[1:4]); chis = tuple(int(x) for x in sys.argv[4].split(','))
    site = SpinHalfSite(conserve='Sz')
    lat = Chain(L, site, bc='open', bc_MPS='finite'); cm = CouplingModel(lat)
    for x in range(L - k):
        cm.add_coupling_term(-0.5, x, x + k, 'Sp', 'Sm', 'Id', plus_hc=True)   # -1/2(S+S- + h.c.) = -(b+b + h.c.)/2 ... scaled below
    M = MPOModel(lat, cm.calc_H_MPO())
    st = ['up' if (i * N) // L != ((i + 1) * N) // L else 'down' for i in range(L)]
    # spread particles evenly over the k sublattices
    occ = np.zeros(L, int); cnt = [0] * k
    for j in range(N):
        x = int((j + 0.5) * L / N)
        while occ[x] or cnt[x % k] >= N // k: x = (x + 1) % L
        occ[x] = 1; cnt[x % k] += 1
    st = ['up' if o else 'down' for o in occ]
    psi = MPS.from_product_state(lat.mps_sites(), st, bc='finite')
    Sx, Ex = exact_S(k, L, N)
    res = []; t0 = time.time()
    for chi in chis:
        info = dmrg.run(psi, M, dict(mixer=True, max_E_err=1e-10, max_S_err=1e-6, min_sweeps=4, max_sweeps=10,
                                     trunc_params=dict(chi_max=chi, svd_min=1e-12), combine=True, max_trunc_err=1.0))
        S = list(map(float, psi.entanglement_entropy()))
        res.append(dict(chi=chi, E=float(info['E']), S=S))
        print(k, L, N, chi, 'E', info['E'], 'Ex', Ex / 2, 'Smid', S[L // 2 - 1], 'exact', Sx[L // 2 - 1], round(time.time() - t0), flush=True)
    os.makedirs('runs', exist_ok=True)
    json.dump(dict(k=k, L=L, N=N, exact=Sx, res=res), open(f'runs/calib_k{k}_L{L}_N{N}.json', 'w'))
