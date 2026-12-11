"""Occupation-basis TeNPy model of the s=1 word model (qubit_midrange_labels allmix/amodel.py), all residue
counts conserved as m separate U(1) charges.

Sites x = 0..L-1 (MPS index = x), hard-core bosons; site x carries charge vector e_{x mod m}.
Allowed configurations (P4): consecutive gaps q=1: g>=4 ; q=3: g>=3, g!=4.  Since min gap >=3, any two
particles at distance <=7 are consecutive, so P4 == no pair at forbidden distance F (q=1: {1,2,3}; q=3: {1,2,4}).

H = sum_x 2t n_x + sum_{g<=8} V(g) n_x n_{x+g} + U sum_{g in F} n_x n_{x+g}
    - t sum_x (T^hop_x + h.c.)  - J sum (T^XL + h.c.) - Js sum (T^XS + h.c.) - J2 sum (T^X02 + h.c.)
Every off-diagonal term T is b^dag..b^dag b..b times a projector Pi_{s in S} (1-n_s) on the spectator sites S
that are at a forbidden distance from exactly one of {initial, final} occupied set of the move (sites at forbidden
distance from both are empty automatically in an allowed state).  With this S, T and T^dag both map allowed ->
allowed, so H is block diagonal in (allowed, forbidden) and the penalty U only needs to lift the forbidden block:
the allowed-sector ground state is EXACT for U large enough (checked by varying U).

Moves (pair moves of a consecutive pair; forward written as (initial offsets) -> (final offsets)):
  q=1 XL: {0,5}->{1,8}, {0,5}->{-3,4};  X02: {0,6}->{-2,4}
  q=3 XL: {0,5}->{2,9}, {0,5}->{-4,3};  XS: {0,5}->{-1,6}
H contains -J*forward - conj(J)*reverse; all couplings here real.
"""
import numpy as np
from tenpy.linalg import np_conserved as npc
from tenpy.networks.site import Site
from tenpy.models.lattice import Lattice
from tenpy.models.model import CouplingModel, MPOModel

def params(q):
    if q == 1:
        t = 1.0
        V = {4: -2.0, 5: 10/3, 6: 14/3}
        dV = {5: -16/3, 6: -20/3, 7: -2.0}
        return dict(m=4, t=t, F=(1, 2, 3), V0=V, dVs1=dV,
                    moves={'XL': [((0, 5), (1, 8)), ((0, 5), (-3, 4))], 'X02': [((0, 6), (-2, 4))]})
    if q == 3:
        t = 128/3
        V = {3: -2*t, 8: 8.0}
        dV = {5: -2*t, 7: -2*t, 8: -8.0}
        return dict(m=3, t=t, F=(1, 2, 4), V0=V, dVs1=dV,
                    moves={'XL': [((0, 5), (2, 9)), ((0, 5), (-4, 3))], 'XS': [((0, 5), (-1, 6))]})
    raise ValueError(q)

def Vtot(q, s1=True):
    p = params(q); V = dict(p['V0'])
    if s1:
        for g, v in p['dVs1'].items(): V[g] = V.get(g, 0.0) + v
    return {g: v for g, v in V.items() if abs(v) > 1e-14}

def make_site(a, m):
    chinfo = npc.ChargeInfo([1] * m, [f'N{b}' for b in range(m)])
    qf = np.zeros((2, m), int); qf[1, a] = 1
    leg = npc.LegCharge.from_qflat(chinfo, qf)
    B = np.array([[0., 1.], [0., 0.]])
    return Site(leg, ['0', '1'], sort_charge=False, B=B, Bd=B.T.copy(), N=np.diag([0., 1.]), P0=np.diag([1., 0.]))

def spectators(ini, fin, F, L, periodic):
    """Sites at forbidden distance from exactly one of the sets ini, fin (excluding ini|fin)."""
    touched = set(ini) | set(fin)
    def near(S):
        out = set()
        for x in S:
            for d in F:
                for y in (x + d, x - d):
                    if periodic: y %= L
                    if 0 <= y < L: out.add(y)
        return out
    A, B = near(ini) - touched, near(fin) - touched
    return sorted(A ^ B)

def move_terms(q, L, periodic):
    """List of (family, ini_sites, fin_sites, spectators) for all forward moves (h.c. added separately)."""
    p = params(q); m, F = p['m'], p['F']; out = []
    def place(offs, x):
        ys = [x + o for o in offs]
        if periodic: return [y % L for y in ys]
        if min(ys) < 0 or max(ys) >= L: return None
        return ys
    for x in range(L):
        ini, fin = place((0,), x), place((m,), x)
        if ini and fin: out.append(('hop', ini, fin, spectators(ini, fin, F, L, periodic)))
        for fam, mv in p['moves'].items():
            for io, fo in mv:
                ini, fin = place(io, x), place(fo, x)
                if ini is None or fin is None: continue
                out.append((fam, ini, fin, spectators(ini, fin, F, L, periodic)))
    return out

class OccModel(CouplingModel, MPOModel):
    def __init__(self, q, L, J=0.0, Js=None, J2=None, U=100.0, periodic=False, s1=True, extra_V=None):
        p = params(q); m, t = p['m'], p['t']
        assert L % m == 0
        self.q, self.m, self.t, self.Lsites = q, m, t, L
        sites = [make_site(a, m) for a in range(m)]
        lat = Lattice([L // m], sites, bc='periodic' if periodic else 'open', bc_MPS='finite',
                      basis=np.array([[float(m)]]), positions=np.arange(m)[:, None].astype(float))
        CouplingModel.__init__(self, lat)
        Js = J if Js is None else Js
        J2 = J if J2 is None else J2
        coup = {'hop': t, 'XL': J * t, 'XS': Js * t, 'X02': J2 * t}
        V = Vtot(q, s1)
        for g, v in (extra_V or {}).items(): V[g] = V.get(g, 0.0) + v
        for g in p['F']: V[g] = V.get(g, 0.0) + U * t
        for x in range(L):
            self.add_onsite_term(2 * t, x, 'N')
            for g, v in V.items():
                y = x + g
                if periodic: y %= L
                elif y >= L: continue
                i, j = sorted((x, y))
                self.add_coupling_term(v, i, j, 'N', 'N')
        self.nterms = 0
        for fam, ini, fin, S in move_terms(q, L, periodic):
            c = coup[fam]
            if c == 0: continue
            for (a, b, oa, ob) in ((ini, fin, 'B', 'Bd'), (fin, ini, 'B', 'Bd')):
                ops = {}
                for x in a: ops[x] = oa
                for x in b: ops[x] = ob
                for x in S: ops[x] = 'P0'
                idx = sorted(ops)
                self.add_multi_coupling_term(-c, idx, [ops[i] for i in idx], ['Id'] * (len(idx) - 1))
                self.nterms += 1
        MPOModel.__init__(self, lat, self.calc_H_MPO())
