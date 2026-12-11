"""Uniform m-label chain, open boundary, TeNPy 1.1.1 finite two-site DMRG with U(1)^{m-1} label counts.

  h = sG * sum_{a!=b} |ba><ab|  +  x * sum_a |aa><aa|      (units |G| = 1, constant A dropped)
  sG = +1 (G > 0) or -1 (G < 0);  x = (A0 - A)/|G|.  x = 1, sG = +1 is the SU(m) ULS point h = P.

usage: python lcm_dmrg.py m L x chi1,chi2,... [sG] [content a0,a1,..] [init: rr|blk]
Appends one JSON line per chi to data/runs.jsonl (E, S profile, max trunc err of last sweep, chi used, time).
Independent code (ladder_scoring/labelchain_m), Claude Opus 5.5 for Sal Pace, 2026-12-11.
"""
import os, sys, json, time, warnings
import numpy as np
warnings.filterwarnings('ignore')
from tenpy.linalg import np_conserved as npc
from tenpy.networks.site import Site
from tenpy.networks.mps import MPS
from tenpy.models.model import CouplingMPOModel
from tenpy.algorithms import dmrg
import logging; logging.disable(logging.WARNING)

HERE = os.path.dirname(os.path.abspath(__file__))


class LabelSite(Site):
    def __init__(self, m):
        names = ['N%d' % a for a in range(1, m)]
        chinfo = npc.ChargeInfo([1] * (m - 1), names)
        q = [[1 if b == a else 0 for b in range(1, m)] for a in range(m)]   # label 0 carries no charge
        leg = npc.LegCharge.from_qflat(chinfo, q)
        ops = {}
        for a in range(m):
            for b in range(m):
                E = np.zeros((m, m)); E[a, b] = 1; ops['E%d_%d' % (a, b)] = E   # |a><b|
        super().__init__(leg, [str(a) for a in range(m)], sort_charge=True, **ops)


class UniformLC(CouplingMPOModel):
    def init_sites(self, p):
        return LabelSite(p.get('m', 3))

    def init_terms(self, p):
        m, x, sG = p.get('m', 3), p.get('x', 1.0), p.get('sG', 1)
        for a in range(m):
            self.add_coupling(float(x), 0, 'E%d_%d' % (a, a), 0, 'E%d_%d' % (a, a), 1)
            for b in range(m):
                if a != b:   # |ab> -> |ba>: site0 a->b, site1 b->a
                    self.add_coupling(float(sG), 0, 'E%d_%d' % (b, a), 0, 'E%d_%d' % (a, b), 1)


def initial_word(m, L, content, init):
    rem = list(content)
    if init == 'blk':
        return sum(([a] * c for a, c in enumerate(content)), [])
    word, a = [], 0
    while len(word) < L:
        if rem[a % m] > 0:
            word.append(a % m); rem[a % m] -= 1
        a += 1
    return word


def run(m, L, x, chis, sG=1, content=None, init='rr', out=None, sweeps=10):
    if content is None:
        content = [L // m + (1 if a < L % m else 0) for a in range(m)]
    M = UniformLC(dict(m=m, x=x, sG=sG, L=L, lattice='Chain', bc_MPS='finite', bc_x='open'))
    psi = MPS.from_product_state(M.lat.mps_sites(), [str(w) for w in initial_word(m, L, content, init)], bc='finite')
    res = []
    for chi in chis:
        t = time.time()
        pars = dict(mixer=True, max_E_err=1e-9, max_S_err=1e-4, min_sweeps=3, max_sweeps=sweeps, combine=True, max_trunc_err=1.0,
                    trunc_params=dict(chi_max=chi, svd_min=1e-12))
        info = dmrg.run(psi, M, pars)
        st = info['sweep_statistics']
        S = psi.entanglement_entropy().tolist()
        r = dict(m=m, L=L, x=x, sG=sG, content=list(content), init=init, chi=chi, E=float(info['E']), S=S,
                 trunc=float(st['max_trunc_err'][-1]), chi_used=int(max(psi.chi)), sweeps=len(st['E']),
                 dE_last=float(abs(st['E'][-1] - st['E'][-2])) if len(st['E']) > 1 else None,
                 sec=round(time.time() - t, 1))
        print(json.dumps({k: v for k, v in r.items() if k != 'S'}), 'Smid %.5f' % S[L // 2 - 1], flush=True)
        if out:
            with open(out, 'a') as f:
                f.write(json.dumps(r) + '\n')
        res.append(r)
    return res


if __name__ == '__main__':
    m, L, x = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    chis = [int(c) for c in sys.argv[4].split(',')]
    sG = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    cont = [int(c) for c in sys.argv[6].split(',')] if len(sys.argv) > 6 and sys.argv[6] != '-' else None
    init = sys.argv[7] if len(sys.argv) > 7 else 'rr'
    os.makedirs(os.path.join(HERE, 'data'), exist_ok=True)
    run(m, L, x, chis, sG, cont, init, out=os.path.join(HERE, 'data', 'runs.jsonl'))
