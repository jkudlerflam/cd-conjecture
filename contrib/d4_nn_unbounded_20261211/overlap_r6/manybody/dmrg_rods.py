"""Finite DMRG (TeNPy, U(1)_N x U(1)_Sz) for SU(2) rods (n = 2) on an open chain: flat step V(r) = U, 0 <= r < s
(r = 0 is the on-site Hubbard term between unlike labels).  Measures S(l) and the label gap E(Sz=1) - E(Sz=0).
usage: python dmrg_rods.py L N s U chi [Vlike_r>=1 offset dV]   -> data/dmrg.jsonl
dV != 0 makes overlaps of like labels cost U + dV and of unlike labels U (label-dependent overlap cost)."""
import os, sys, json, time
os.environ.setdefault('OMP_NUM_THREADS', '2')
import numpy as np
from tenpy.networks.site import SpinHalfFermionSite
from tenpy.models.model import CouplingMPOModel
from tenpy.models.lattice import Chain
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
import warnings; warnings.filterwarnings('ignore')


class Rods(CouplingMPOModel):
    def init_sites(self, p):
        return SpinHalfFermionSite(cons_N='N', cons_Sz='Sz')

    def init_lattice(self, p):
        return Chain(p.get('L', 32), self.init_sites(p), bc='open', bc_MPS='finite')

    def init_terms(self, p):
        t, U, s, dV = p.get('t', 1.), p.get('U', 1.), p.get('s', 1), p.get('dV', 0.)
        for sp_ in ['u', 'd']:
            self.add_coupling(-t, 0, 'Cd' + sp_, 0, 'C' + sp_, 1, plus_hc=True)
        self.add_onsite(U, 0, 'NuNd')
        for r in range(1, s):
            # like pairs cost U + dV, unlike U
            self.add_coupling(U + dV, 0, 'Nu', 0, 'Nu', r)
            self.add_coupling(U + dV, 0, 'Nd', 0, 'Nd', r)
            self.add_coupling(U, 0, 'Nu', 0, 'Nd', r)
            self.add_coupling(U, 0, 'Nd', 0, 'Nu', r)


def run(L, N, s, U, chi, dV=0.0, Sz2=0, seed=0):
    M = Rods(dict(L=L, U=U, s=s, dV=dV))
    # initial product state: rods spread uniformly, alternating labels; Sz2 = 2*Sz
    st = ['empty'] * L
    pos = np.linspace(0, L - 1, N).round().astype(int)
    nup = (N + Sz2) // 2
    labs = ['up' if i % 2 == 0 else 'down' for i in range(N)]
    k = labs.count('up')
    i = 0
    while k < nup:
        if labs[i] == 'down': labs[i] = 'up'; k += 1
        i += 1
    for p_, l_ in zip(pos, labs): st[p_] = l_
    psi = MPS.from_product_state(M.lat.mps_sites(), st, bc='finite')
    pars = dict(mixer=True, max_E_err=1e-10, max_S_err=1e-6, min_sweeps=6, max_sweeps=40,
                trunc_params=dict(chi_max=chi, svd_min=1e-10),
                chi_list={0: 32, 4: 64, 8: chi // 2, 12: chi})
    info = dmrg.run(psi, M, pars)
    return info['E'], psi


if __name__ == '__main__':
    L, N, s = map(int, sys.argv[1:4]); U = float(sys.argv[4]); chi = int(sys.argv[5])
    dV = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0
    t0 = time.time()
    E0, psi = run(L, N, s, U, chi, dV)
    S = psi.entanglement_entropy()
    E1, _ = run(L, N, s, U, chi, dV, Sz2=2)
    rec = dict(L=L, N=N, s=s, U=U, dV=dV, chi=chi, E0=E0, E1=E1, gap=E1 - E0, Lgap=L * (E1 - E0), S=list(S),
               maxchi=int(max(psi.chi)), sec=time.time() - t0)
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from cfit import obc_c
    rec['c_obc'] = obc_c(S, L)
    print(json.dumps({k: v for k, v in rec.items() if k != 'S'}), flush=True)
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'dmrg.jsonl'), 'a').write(json.dumps(rec) + '\n')
