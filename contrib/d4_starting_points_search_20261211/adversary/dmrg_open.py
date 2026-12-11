"""Finite open-chain DMRG (TeNPy) for a generic d=4 NN bond with abelian charges (adversary, independent code).
Usage: python dmrg_open.py NAME L chi1,chi2,... [sweeps]
Charges: s32/p4c/cut/sp4 -> Sz (2m); su4/xxz -> U(1)^3 colour numbers; four -> (2Sz, 2Tz).
Writes data/dmrg_open.jsonl with entanglement profile per chi."""
import os, sys, json, time
import numpy as np
from tenpy.linalg import np_conserved as npc
from tenpy.networks.site import Site
from tenpy.networks.mps import MPS
from tenpy.models.model import CouplingMPOModel
from tenpy.algorithms import dmrg
import warnings; warnings.filterwarnings('ignore')
from edring import registry

def charges_for(name):
    if name.startswith(('s32', 'p4c', 'cut', 'sp4')):
        return [[3], [1], [-1], [-3]], ['2Sz']        # basis m = 3/2..-3/2
    if name.startswith(('su4', 'xxz')):
        return [[1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 0]], ['n0', 'n1', 'n2']
    if name == 'four':   # index 2*s+t, s,t=0 -> up
        return [[1, 1], [1, -1], [-1, 1], [-1, -1]], ['2Sz', '2Tz']
    raise ValueError

def init_state(name, L):
    if name.startswith(('s32', 'p4c', 'cut', 'sp4')):
        return [0, 3] * (L // 2)            # Sz = 0
    if name.startswith(('su4', 'xxz')):
        return [i % 4 for i in range(L)]
    if name == 'four':
        return [0, 3, 1, 2] * (L // 4) + [0, 3] * ((L % 4) // 2)

class Bond(CouplingMPOModel):
    def init_sites(self, p):
        name = p.get('name', 'su4')
        q, nm = charges_for(name)
        chinfo = npc.ChargeInfo([1] * len(nm), nm)
        leg = npc.LegCharge.from_qflat(chinfo, q)
        ops = {}
        for i in range(4):
            for j in range(4):
                E = np.zeros((4, 4)); E[i, j] = 1; ops[f'E{i}{j}'] = E
        return Site(leg, [str(i) for i in range(4)], sort_charge=True, **ops)
    def init_terms(self, p):
        h = p.get('h', None)
        for a in range(4):
            for b in range(4):
                for a2 in range(4):
                    for b2 in range(4):
                        c = h[a * 4 + b, a2 * 4 + b2]
                        if abs(c) > 1e-13:
                            self.add_coupling(c, 0, f'E{a}{a2}', 0, f'E{b}{b2}', 1)

def run(name, L, chis, sweeps=12, out='data/dmrg_open.jsonl'):
    h = registry(name); h = (h + h.T) / 2
    M = Bond(dict(name=name, h=h, L=L, bc_MPS='finite', bc_x='open', lattice='Chain'))
    psi = MPS.from_product_state(M.lat.mps_sites(), init_state(name, L), bc='finite')
    res = []
    for chi in chis:
        t = time.time()
        params = dict(mixer=True, max_E_err=1e-10, max_S_err=1e-6, min_sweeps=3, max_sweeps=sweeps,
                      trunc_params=dict(chi_max=chi, svd_min=1e-12), combine=True)
        info = dmrg.run(psi, M, params)
        S = psi.entanglement_entropy().tolist()
        r = dict(name=name, L=L, chi=chi, E=float(info['E']), S=S, trunc=float(np.max(info['sweep_statistics']['max_trunc_err'][-1:])),
                 sec=time.time() - t, sweeps=len(info['sweep_statistics']['E']))
        print(json.dumps({k: v for k, v in r.items() if k != 'S'}), 'Smid', S[L // 2 - 1]); sys.stdout.flush()
        with open(out, 'a') as f: f.write(json.dumps(r) + '\n')
        res.append(r)
    return res

if __name__ == '__main__':
    name, L = sys.argv[1], int(sys.argv[2]); chis = [int(x) for x in sys.argv[3].split(',')]
    sw = int(sys.argv[4]) if len(sys.argv) > 4 else 12
    run(name, L, chis, sw)
