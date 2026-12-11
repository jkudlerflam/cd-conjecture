"""DMRG (TeNPy 1.1) for the allmix eps^6 effective word model at the equal-contact (s=1) point.

Model (units of t; same as adversary/round2/med.py and allmix/amodel.py):
  hard-core particles on sites x=0..L-1; forbidden pair distances q=1 (m=4): {1,2,3}; q=3 (m=3): {1,2,4}
  H = -sum_x (b+_{x+m} b_x + h.c.)  - 2 sum_{d in C} n_x n_{x+d}  + 2N  - J XL - Js XS - J2 X02  (+ V8 n_x n_{x+8}, q=3)
  C = {4,5,6,7} (q=1), {3,5,7} (q=3);  V8 = 0 by default (s=1 point as in allmix scan / med default dV8)
  q=1 XL: (x,x+5)->(x+1,x+8),(x-3,x+4); X02: (x,x+6)->(x-2,x+4)     (+ reverses)
  q=3 XL: (x,x+5)->(x+2,x+9),(x-4,x+3); XS: (x,x+5)->(x-1,x+6)       (+ reverses)
Encoding: block B = sites mB..mB+m-1 (at most one particle per block); local state 0=empty, 1+r = particle at
residue r. U(1)^m conserved (N_r). Every move is a product of single-site ops times projectors (empty) on all sites
at forbidden distance from the old and new positions, so the valid subspace is invariant; invalid configurations
get a penalty U (default 20) on forbidden pairs. bc='open' (default) or 'periodic' (wrap terms as long-range MPO).
"""
import os, warnings, itertools
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np, logging
logging.getLogger('tenpy').setLevel(logging.ERROR)
warnings.filterwarnings('ignore')
from tenpy.networks.site import Site
from tenpy.networks.mps import MPS
from tenpy.linalg import np_conserved as npc
from tenpy.models.lattice import Chain
from tenpy.models.model import CouplingModel, MPOModel
from tenpy.algorithms import dmrg

FORB = {1: (1, 2, 3), 3: (1, 2, 4)}
CONT = {1: (4, 5, 6, 7), 3: (3, 5, 7)}
MM = {1: 4, 3: 3}
MOVES = {1: {'XL': [(5, 1, 3), (5, -3, -1)], 'X02': [(6, -2, -2)]},
         3: {'XL': [(5, 2, 4), (5, -4, -2)], 'XS': [(5, -1, 1)]}}


class BlockSite(Site):
    def __init__(self, m):
        self.m = m; d = m + 1
        chinfo = npc.ChargeInfo([1] * m, [f'N{r}' for r in range(m)])
        q = np.zeros((d, m), int)
        for r in range(m): q[1 + r, r] = 1
        leg = npc.LegCharge.from_qflat(chinfo, q)
        ops = {}
        for r in range(m):
            n = np.zeros((d, d)); n[1 + r, 1 + r] = 1; ops[f'n{r}'] = n
        ops['Ntot'] = np.diag([0.] + [1.] * m)
        Site.__init__(self, leg, ['e'] + [f'p{r}' for r in range(m)], **ops)
        self.cache = {}

    def blockop(self, sops):
        """sops: tuple of m single-site op codes in {'I','P0','c','cd','n'} -> registered op name."""
        key = 'B_' + '_'.join(sops)
        if key in self.cache: return key
        m = self.m; d = m + 1; M = np.zeros((d, d))
        for s in range(d):
            occ = [0] * m
            if s: occ[s - 1] = 1
            amp = 1.0
            for k, o in enumerate(sops):
                if o == 'P0' or o == 'n':
                    if occ[k] != (1 if o == 'n' else 0): amp = 0
                elif o == 'c':
                    if occ[k] != 1: amp = 0
                    else: occ[k] = 0
                elif o == 'cd':
                    if occ[k] != 0: amp = 0
                    else: occ[k] = 1
            if amp == 0 or sum(occ) > 1: continue
            s2 = 0 if sum(occ) == 0 else 1 + occ.index(1)
            M[s2, s] = amp
        self.add_op(key, M)
        self.cache[key] = 1
        return key


def site_terms(q, L, J=0., Js=None, J2=0., V8=0., U=20., bc='open'):
    """List of (coef, {site: op}) terms in site language. Hermitian conjugates included explicitly."""
    m = MM[q]; F = FORB[q]; Js = J if Js is None else Js
    per = bc == 'periodic'
    def S(x):
        if per: return x % L
        return x if 0 <= x < L else None
    terms = []
    def move(coef, old, new):
        sites = [S(x) for x in old + new]
        if any(s is None for s in sites): return
        if len(set(sites)) < len(sites): return
        o, n = sites[:len(old)], sites[len(old):]
        dct = {s: 'c' for s in o}; dct.update({s: 'cd' for s in n})
        for p in old + new:
            for d in F:
                for y in (p + d, p - d):
                    sy = S(y)
                    if sy is None or sy in dct: continue
                    dct[sy] = 'P0'
        terms.append((coef, dct))
        # h.c.
        dh = {s: ({'c': 'cd', 'cd': 'c'}.get(v, v)) for s, v in dct.items()}
        terms.append((np.conj(coef), dh))
    for x in range(L):
        move(-1.0, [x], [x + m])
    coup = dict(XL=J, XS=Js, X02=J2)
    for fam, mv in MOVES[q].items():
        c = coup[fam]
        if c == 0: continue
        for (g, d1, d2) in mv:
            for x in range(L):
                move(-c, [x, x + g], [x + d1, x + g + d2])
    for x in range(L):
        for d in CONT[q]:
            if S(x + d) is not None: terms.append((-2.0, {x: 'n', S(x + d): 'n'}))
        if V8 and S(x + 8) is not None: terms.append((V8, {x: 'n', S(x + 8): 'n'}))
        for d in F:
            if S(x + d) is not None and (x // m) != (S(x + d) // m): terms.append((U, {x: 'n', S(x + d): 'n'}))
    return terms


def build_model(q, L, bc='open', **kw):
    m = MM[q]; assert L % m == 0; Lb = L // m
    site = BlockSite(m)
    lat = Chain(Lb, site, bc='open', bc_MPS='finite')
    cm = CouplingModel(lat)
    for coef, dct in site_terms(q, L, bc=bc, **kw):
        blocks = {}
        for s, o in dct.items():
            blocks.setdefault(s // m, ['I'] * m)[s % m] = o
        bl = sorted(blocks)
        names = [site.blockop(tuple(blocks[b])) for b in bl]
        if len(bl) == 1:
            cm.add_onsite_term(coef, bl[0], names[0])
        else:
            cm.add_multi_coupling_term(coef, bl, names, ['Id'] * (len(bl) - 1))
    H = cm.calc_H_MPO()
    return MPOModel(lat, H), site


def valid_config(q, L, comp, rng, tries=2000, bc='open'):
    m = MM[q]; F = FORB[q]; N = sum(comp)
    for t in range(tries):
        labs = [r for r in range(m) for _ in range(comp[r])]; rng.shuffle(labs)
        xs = []; ok = True
        for i, r in enumerate(labs):
            target = int(round((i + 0.5) * L / N)) - m
            x = max(target, (xs[-1] + 1) if xs else 0)
            while True:
                if x >= L: ok = False; break
                if x % m == r and all((x - y) not in F for y in xs[-2:]) and \
                        (not bc == 'periodic' or True): break
                x += 1
            if not ok: break
            xs.append(x)
        if ok and bc == 'periodic':
            ok = all(((xs[0] + L - y) not in F) for y in xs[-2:]) and (L - xs[-1] + xs[0]) not in F
        if ok: return xs
    raise RuntimeError('no valid config')


def init_mps(model, site, q, L, comp, seed=0, bc='open'):
    m = MM[q]; Lb = L // m
    xs = valid_config(q, L, comp, np.random.default_rng(seed), bc=bc)
    st = ['e'] * Lb
    for x in xs: st[x // m] = f'p{x % m}'
    return MPS.from_product_state(model.lat.mps_sites(), st, bc='finite')


def run(q, L, comp, chis=(64, 128, 256), bc='open', seed=0, sweeps=12, mixer=True, psi=None, **kw):
    model, site = build_model(q, L, bc=bc, **kw)
    if psi is None: psi = init_mps(model, site, q, L, comp, seed, bc=bc)
    out = []
    N = sum(comp)
    for chi in chis:
        pars = dict(mixer=mixer, max_E_err=1e-10, max_S_err=1e-6, min_sweeps=4, max_sweeps=sweeps,
                    trunc_params=dict(chi_max=chi, svd_min=1e-12),
                    combine=True, max_trunc_err=1.0)
        info = dmrg.run(psi, model, pars)
        E = float(np.real(info['E'])) + 2 * N
        S = list(map(float, psi.entanglement_entropy()))
        dens = np.array([psi.expectation_value(f'n{r}') for r in range(MM[q])])  # m x Lb
        err = float(np.max(info['sweep_statistics']['max_trunc_err'][-1:])) if 'sweep_statistics' in info else None
        out.append(dict(chi=chi, E=E, S=S, dens=dens.tolist(), trunc=err,
                        chi_used=int(max(psi.chi))))
    return out, psi, model
