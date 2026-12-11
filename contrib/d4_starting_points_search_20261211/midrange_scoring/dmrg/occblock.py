"""Blocked version of occmodel: block = bs consecutive sites (bs = 8 at q=1, 9 at q=3) is one MPS site whose basis is
the internally allowed configurations of the block (d = 19 at q=1).  Every off-diagonal move (span <= 10) changes
at most two consecutive blocks, so two-site DMRG updates reach every move directly.  Every site-level term of occmodel
(same move list and spectator projectors, occmodel.move_terms) is mapped to block operators by multiplying the
site operators inside each block on the 2^m Fock space and projecting to <=1 particle.  The allowed subspace is
invariant (see occmodel docstring), so the allowed-sector ground state is exact for large penalty U."""
import numpy as np, itertools
from tenpy.linalg import np_conserved as npc
from tenpy.networks.site import Site
from tenpy.models.lattice import Chain
from tenpy.models.model import CouplingModel, MPOModel
from occmodel import params, Vtot, move_terms

_b = np.array([[0., 1.], [0., 0.]])
SOP = {'B': _b, 'Bd': _b.T.copy(), 'N': np.diag([0., 1.]), 'P0': np.diag([1., 0.]), 'Id': np.eye(2)}

class BlockSite(Site):
    """Block of bs sites; local basis = all configurations of the block with no internal forbidden pair."""
    def __init__(self, m, bs, F):
        chinfo = npc.ChargeInfo([1] * m, [f'N{b}' for b in range(m)])
        masks = [s for s in range(2 ** bs)
                 if not any((s >> i) & 1 and (s >> (i + d)) & 1 for i in range(bs) for d in F if i + d < bs)]
        qf = np.array([[sum((s >> i) & 1 for i in range(bs) if i % m == a) for a in range(m)] for s in masks])
        leg = npc.LegCharge.from_qflat(chinfo, qf)
        Site.__init__(self, leg, [f's{s}' for s in masks], sort_charge=False)
        self.m, self.bs, self.masks = m, bs, masks
        self.emb = np.zeros((2 ** bs, len(masks)))
        for k, s in enumerate(masks): self.emb[s, k] = 1
        self.cache = {}
        for a in range(m):    # residue-a count in the block
            self.add_op(f'R{a}', np.diag([float(sum((s >> i) & 1 for i in range(bs) if i % m == a)) for s in masks]))
        for i in range(bs):   # density of site offset i
            self.add_op(f'n{i}', np.diag([float((s >> i) & 1) for s in masks]))
    def op_for(self, ops):
        """ops: dict offset->site-op name. Returns name of the block operator."""
        key = tuple(sorted(ops.items()))
        if key in self.cache: return self.cache[key]
        M = np.eye(1)
        for a in reversed(range(self.m)):        # Fock space ordering: bit a <-> kron position (m-1-a)
            M = np.kron(M, SOP[ops.get(a, 'Id')]) if False else M
        # build explicitly to avoid ordering mistakes
        dim = 2 ** self.bs; F = np.zeros((dim, dim))
        for s in range(dim):
            amp = 1.0; out = s
            for a, o in ops.items():
                bit = (out >> a) & 1
                mat = SOP[o]; col = bit
                row = [r for r in range(2) if mat[r, col] != 0]
                if not row: amp = 0; break
                r = row[0]; amp *= mat[r, col]
                out = (out & ~(1 << a)) | (r << a)
            if amp: F[out, s] += amp
        Mb = self.emb.T @ F @ self.emb
        name = f'O{len(self.cache)}'
        self.add_op(name, Mb)
        self.cache[key] = name
        return name

class BlockModel(CouplingModel, MPOModel):
    def __init__(self, q, L, J=0.0, Js=None, J2=None, U=100.0, periodic=False, s1=True, extra_V=None):
        p = params(q); m, t = p['m'], p['t']
        assert L % m == 0
        self.q, self.m, self.t, self.Lsites = q, m, t, L
        bs = {1: 8, 3: 9}[q]     # every move (span <= 10 sites incl. q=3) touches <= 2 consecutive blocks
        assert L % bs == 0
        site = BlockSite(m, bs, p['F']); self.bsite = site; self.bs = bs
        nb = L // bs
        lat = Chain(nb, site, bc='periodic' if periodic else 'open', bc_MPS='finite')
        CouplingModel.__init__(self, lat)
        Js = J if Js is None else Js; J2 = J if J2 is None else J2
        coup = {'hop': t, 'XL': J * t, 'XS': Js * t, 'X02': J2 * t}
        V = Vtot(q, s1)
        for g, v in (extra_V or {}).items(): V[g] = V.get(g, 0.0) + v
        for g in p['F']: V[g] = V.get(g, 0.0) + U * t
        terms = []   # (strength, {site: op})
        for x in range(L):
            terms.append((2 * t, {x: 'N'}))
            for g, v in V.items():
                y = x + g
                if periodic: y %= L
                elif y >= L: continue
                terms.append((v, {x: 'N', y: 'N'}))
        for fam, ini, fin, S in move_terms(q, L, periodic):
            c = coup[fam]
            if c == 0: continue
            for a, b in ((ini, fin), (fin, ini)):
                ops = {x: 'B' for x in a}; ops.update({x: 'Bd' for x in b}); ops.update({x: 'P0' for x in S})
                terms.append((-c, ops))
        self.nterms = len(terms)
        for st, ops in terms:
            blocks = {}
            for x, o in ops.items(): blocks.setdefault(x // bs, {})[x % bs] = o
            bi = sorted(blocks)
            names = [site.op_for(blocks[b]) for b in bi]
            if len(bi) == 1: self.add_onsite_term(st, bi[0], names[0])
            else: self.add_multi_coupling_term(st, bi, names, ['Id'] * (len(bi) - 1))
        MPOModel.__init__(self, lat, self.calc_H_MPO())
