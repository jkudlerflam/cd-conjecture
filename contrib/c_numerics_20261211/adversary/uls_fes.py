"""Adversary: independent SU(3) ULS chain (H = sum_i P_{i,i+1}, P = permutation of two 3-state
sites, i.e. the logical chain of the range-10 wall-spacing chain at lambda = J) by iDMRG with a
3-site unit cell, finite-entanglement scaling S = (c/6) ln xi. Own model code (tenpy core only).
Usage: python3 uls_fes.py out.json chi1,chi2,..."""
import sys, json, time
import numpy as np
from tenpy.linalg import np_conserved as npc
from tenpy.networks.site import Site
from tenpy.models.lattice import Chain
from tenpy.models.model import CouplingMPOModel
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg

def su3_site():
    ci = npc.ChargeInfo([1, 1], ['q1', 'q2'])
    leg = npc.LegCharge.from_qflat(ci, [[1, 0], [0, 1], [-1, -1]])
    ops = {}
    for a in range(3):
        for b in range(3):
            M = np.zeros((3, 3)); M[a, b] = 1.0
            ops[f'E{a}{b}'] = M
    return Site(leg, ['0', '1', '2'], **ops)

class ULS(CouplingMPOModel):
    def init_sites(self, p):
        return su3_site()
    def init_terms(self, p):
        for a in range(3):
            for b in range(3):
                self.add_coupling(1.0, 0, f'E{a}{b}', 0, f'E{b}{a}', 1)

if __name__ == '__main__':
    out, chis = sys.argv[1], [int(c) for c in sys.argv[2].split(',')]
    M = ULS(dict(L=3, bc_MPS='infinite', lattice='Chain'))
    psi = MPS.from_product_state(M.lat.mps_sites(), ['0', '1', '2'], bc='infinite')
    res = []
    for chi in chis:
        t0 = time.time()
        eng = dmrg.TwoSiteDMRGEngine(psi, M, dict(mixer=True, max_E_err=1e-12, max_S_err=1e-8, min_sweeps=10,
                                                  max_sweeps=60, trunc_params=dict(chi_max=chi, svd_min=1e-12)))
        E, psi = eng.run()
        S = psi.entanglement_entropy()
        xi = psi.correlation_length()
        r = dict(chi=chi, E=float(E), S=[float(s) for s in S], S_mean=float(np.mean(S)), xi=float(xi), t=time.time()-t0)
        res.append(r); print(r, flush=True)
        json.dump(res, open(out, 'w'), indent=1)
    lx = np.log([r['xi'] for r in res]); s = [r['S_mean'] for r in res]
    for k in range(2, len(res)+1):
        print('last', k, 'c =', 6*np.polyfit(lx[-k:], s[-k:], 1)[0])
