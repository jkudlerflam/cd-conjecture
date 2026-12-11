"""Finite DMRG (TeNPy) of the label chain h|ab> = A(b-a)|ab> + G(b-a)|ba>, open chain, conserved content U(1)^m.
Entanglement central charge from S(l) = (c/6) ln[(2N/pi) sin(pi l/N)] + const (OBC), fit on the middle half,
separately for even and odd l (to suppress OBC oscillations), and the mean.

usage: python3 lc_dmrg.py m N chi 'A list' 'G list'  [content e.g. 3,3,3]
Claude Opus 5.5 for Sal Pace, 2026-12-11.
"""
import sys, json, warnings
import numpy as np
warnings.filterwarnings('ignore')
import tenpy
from tenpy.linalg import np_conserved as npc
from tenpy.networks.site import Site
from tenpy.models.model import CouplingMPOModel
from tenpy.models.lattice import Chain
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
import logging; logging.disable(logging.WARNING)


class LabelSite(Site):
    def __init__(self, m):
        chinfo = npc.ChargeInfo([1] * m, ['n%d' % a for a in range(m)])
        charges = [[1 if b == a else 0 for b in range(m)] for a in range(m)]
        leg = npc.LegCharge.from_qflat(chinfo, charges)
        names = [str(a) for a in range(m)]
        ops = {}
        for a in range(m):
            P = np.zeros((m, m)); P[a, a] = 1; ops['P%d' % a] = P
            for b in range(m):
                if a != b:
                    E = np.zeros((m, m)); E[b, a] = 1; ops['E%d%d' % (b, a)] = E   # |b><a|
        super().__init__(leg, names, **ops)


class LabelChain(CouplingMPOModel):
    def init_sites(self, p):
        return LabelSite(p.get('m', 3))

    def init_lattice(self, p):
        return Chain(p.get('N', 12), self.init_sites(p), bc='open', bc_MPS='finite')

    def init_terms(self, p):
        m = p.get('m', 3); A = p.get('A', None); G = p.get('G', None)
        for a in range(m):
            for b in range(m):
                # diagonal A(b-a) P_a (x) P_b
                self.add_coupling(float(A[(b - a) % m]), 0, 'P%d' % a, 0, 'P%d' % b, 1)
                if a != b and G[(b - a) % m] != 0:
                    # |ab> -> |ba| : site0 a->b, site1 b->a
                    self.add_coupling(float(G[(b - a) % m]), 0, 'E%d%d' % (b, a), 0, 'E%d%d' % (a, b), 1)


def run(m, N, chi, A, G, content=None, sweeps=30):
    M = LabelChain(dict(m=m, N=N, A=list(A), G=list(G)))
    if content is None:
        content = [N // m + (1 if a < N % m else 0) for a in range(m)]
    # mixed initial word: round-robin over labels with remaining counts
    rem = list(content); word = []
    a = 0
    while len(word) < N:
        if rem[a % m] > 0:
            word.append(a % m); rem[a % m] -= 1
        a += 1
    psi = MPS.from_product_state(M.lat.mps_sites(), [str(w) for w in word], bc='finite')
    pars = dict(mixer=True, max_E_err=1e-10, max_S_err=1e-6, trunc_params=dict(chi_max=chi, svd_min=1e-10),
                max_sweeps=sweeps, min_sweeps=6, chi_list={0: min(64, chi), 4: chi})
    info = dmrg.run(psi, M, pars)
    S = psi.entanglement_entropy()
    return info['E'], S, psi


def cfit(S, N):
    ls = np.arange(1, N)
    x = np.log((2 * N / np.pi) * np.sin(np.pi * ls / N))
    sel = (ls >= N // 4) & (ls <= 3 * N // 4)
    out = []
    for par in (0, 1):
        s2 = sel & (ls % 2 == par)
        out.append(6 * np.polyfit(x[s2], S[s2], 1)[0])
    allc = 6 * np.polyfit(x[sel], S[sel], 1)[0]
    return out, allc


if __name__ == '__main__':
    m, N, chi = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    A = json.loads(sys.argv[4]); G = json.loads(sys.argv[5])
    cont = [int(x) for x in sys.argv[6].split(',')] if len(sys.argv) > 6 else None
    E, S, psi = run(m, N, chi, A, G, cont)
    ce, call = cfit(S, N)
    sel = (np.arange(1, N) >= max(2, N // 8)) & (np.arange(1, N) <= N - max(2, N // 8))
    xx = np.log((2 * N / np.pi) * np.sin(np.pi * np.arange(1, N) / N))
    cwide = 6 * np.polyfit(xx[sel], S[sel], 1)[0]
    json.dump(dict(m=m, N=N, chi=chi, A=A, G=G, E=E, S=list(map(float, S))),
              open('data/S_m%d_N%d_chi%d_%s.json' % (m, N, chi, abs(hash((tuple(A), tuple(G)))) % 10**6), 'w'))
    print('c_wide(N/8..7N/8) %.3f' % cwide)
    print('m %d N %d chi %d E %.10f  c_even %.3f c_odd %.3f c_all %.3f  Smid %.4f  chi_max_used %d' %
          (m, N, chi, E, ce[0], ce[1], call, S[N // 2 - 1], max(psi.chi)))
