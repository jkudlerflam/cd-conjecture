"""m = 4 (q=1) mobile-label word model WITH the K8 three-body epsilon^6 term, as a blocked TeNPy MPO.

Reuses the scoring-thread occupation model (contrib/d4_starting_points_search_20261211/midrange_scoring/dmrg:
occmodel.params / Vtot / move_terms / spectators, dmrgrun.word_of / place).  What is new here:

  * K3 move (K8 route, mscale/MSCALE.md section 1, audit ledger row 75):
        {x, x+4, x+10} <-> {x-1, x+5, x+9}     amplitude  -c3 * J2 * t  (each direction), c3 = 2/3 by default
    i.e. the same sign as the J2 (0<->2 swap) element, as in the K8 hierarchy output (J2 = -3/16, K3 = -1/8).
    The sign of c3 is a gauge choice: (-1)^{n_odd} flips K3 only (K3 changes n_odd by 3, every other term
    conserves n_odd), so spectra and entanglement do not depend on it.
  * Residue counts are no longer conserved.  K3 changes (n0,n1,n2,n3) by (-2,+2,-1,+1) (anchored at even x; the
    odd-x image has the opposite sign of n_e - n_o).  The remaining abelian symmetry is U(1) N x Z6 with
    Z6 charge (n_even - n_odd) mod 6 (Fourier analysis of the move: only the k=0 and k=pi residue modes survive,
    the pi mode only mod 6).  Site reflection x -> L-1-x (L = 0 mod 4) maps residue r -> 3-r and the Z6 charge
    z -> -z, so sectors 2 and 4 are exactly degenerate on open chains; sector 0 is self-mirror.
  * Block size bs is a parameter.  The K3 move changes sites over a span of 12, so with bs = 8 it can touch three
    consecutive blocks (two-site DMRG + mixer); with bs = 12 (d = 69) every move touches at most two blocks.
"""
import os, sys
import numpy as np
_HERE = os.path.dirname(os.path.abspath(__file__))
_DMRG = os.path.normpath(os.path.join(_HERE, '..', 'd4_starting_points_search_20261211', 'midrange_scoring', 'dmrg'))
if _DMRG not in sys.path: sys.path.insert(0, _DMRG)

from tenpy.linalg import np_conserved as npc
from tenpy.networks.site import Site
from tenpy.networks.mps import MPS
from tenpy.models.lattice import Chain
from tenpy.models.model import CouplingModel, MPOModel
from occmodel import params, Vtot, move_terms, spectators      # noqa: E402  (repo code)
from occblock import SOP                                        # noqa: E402
from dmrgrun import word_of, place                              # noqa: E402

Q = 1                       # m = 4 branch
K3_MOVE = ((0, 4, 10), (-1, 5, 9))
C3_DEFAULT = 2.0 / 3.0


def z6(occ_sites):
    ne = sum(1 for x in occ_sites if x % 2 == 0)
    return (ne - (len(occ_sites) - ne)) % 6


def k3_terms(L, F):
    out = []
    ini0, fin0 = K3_MOVE
    for x in range(L):
        ini = [x + o for o in ini0]; fin = [x + o for o in fin0]
        if min(ini + fin) < 0 or max(ini + fin) >= L: continue
        out.append(('K3', ini, fin, spectators(ini, fin, F, L, False)))
    return out


class K3BlockSite(Site):
    """bs consecutive sites; basis = internally allowed configurations; charges (N, (n_e - n_o) mod 6)."""
    def __init__(self, bs, F, m=4):
        chinfo = npc.ChargeInfo([1, 6], ['N', 'Z6'])
        masks = [s for s in range(2 ** bs)
                 if not any((s >> i) & 1 and (s >> (i + d)) & 1 for i in range(bs) for d in F if i + d < bs)]
        qf = []
        for s in masks:
            occ = [i for i in range(bs) if (s >> i) & 1]
            qf.append([len(occ), z6(occ)])     # bs even, so block offset parity = site parity
        leg = npc.LegCharge.from_qflat(chinfo, np.array(qf, int))
        Site.__init__(self, leg, [f's{s}' for s in masks], sort_charge=False)
        self.m, self.bs, self.masks = m, bs, masks
        self.midx = {s: k for k, s in enumerate(masks)}
        self.cache = {}
        for a in range(m):
            self.add_op(f'R{a}', np.diag([float(sum((s >> i) & 1 for i in range(bs) if i % m == a)) for s in masks]))
        for i in range(bs):
            self.add_op(f'n{i}', np.diag([float((s >> i) & 1) for s in masks]))

    def op_for(self, ops):
        """Block operator for {offset: site-op}, built directly on the allowed basis (equal to emb^T F emb of
        occblock.BlockSite.op_for, without the 2^bs dense intermediate)."""
        key = tuple(sorted(ops.items()))
        if key in self.cache: return self.cache[key]
        d = len(self.masks); M = np.zeros((d, d))
        for k, s in enumerate(self.masks):
            amp = 1.0; out = s
            for a, o in ops.items():
                bit = (out >> a) & 1; mat = SOP[o]
                rows = [r for r in range(2) if mat[r, bit] != 0]
                if not rows: amp = 0.0; break
                r = rows[0]; amp *= mat[r, bit]; out = (out & ~(1 << a)) | (r << a)
            if amp and out in self.midx: M[self.midx[out], k] += amp
        name = f'O{len(self.cache)}'
        self.add_op(name, M)
        self.cache[key] = name
        return name


class K3BlockModel(CouplingModel, MPOModel):
    def __init__(self, L, J, J2=None, c3=C3_DEFAULT, U=5.0, bs=8):
        p = params(Q); m, t, F = p['m'], p['t'], p['F']
        assert L % m == 0 and L % bs == 0 and bs % 2 == 0
        J2 = J if J2 is None else J2
        self.m, self.t, self.Lsites, self.bs = m, t, L, bs
        self.J, self.J2, self.c3, self.U = J, J2, c3, U
        site = K3BlockSite(bs, F, m); self.bsite = site
        lat = Chain(L // bs, site, bc='open', bc_MPS='finite')
        CouplingModel.__init__(self, lat)
        coup = {'hop': t, 'XL': J * t, 'X02': J2 * t, 'K3': c3 * J2 * t}
        V = Vtot(Q, True)
        for g in F: V[g] = V.get(g, 0.0) + U * t
        terms = []
        for x in range(L):
            terms.append((2 * t, {x: 'N'}))
            for g, v in V.items():
                if x + g < L: terms.append((v, {x: 'N', x + g: 'N'}))
        moves = move_terms(Q, L, False) + k3_terms(L, F)
        self.nmoves = {}
        for fam, ini, fin, S in moves:
            c = coup[fam]
            if c == 0: continue
            self.nmoves[fam] = self.nmoves.get(fam, 0) + 1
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


def sector_composition(N, z):
    """A residue composition (n0,n1,n2,n3) with total N and (n_e - n_o) = z mod 6, as balanced as possible."""
    for dz in sorted(range(-N, N + 1), key=abs):
        if (dz - z) % 6 == 0 and (N + dz) % 2 == 0 and abs(dz) <= N:
            ne, no = (N + dz) // 2, (N - dz) // 2
            return ((ne + 1) // 2, (no + 1) // 2, ne // 2, no // 2)
    raise ValueError((N, z))


def sector_compositions(N, z, kmax=8):
    """The kmax most balanced compositions (smallest sum_a (n_a - N/4)^2) in Z6 sector z; ties by lexicographic order."""
    out = []
    for n0 in range(N + 1):
        for n1 in range(N + 1 - n0):
            for n2 in range(N + 1 - n0 - n1):
                c = (n0, n1, n2, N - n0 - n1 - n2)
                if (c[0] + c[2] - c[1] - c[3]) % 6 == z:
                    out.append((sum((x - N / 4) ** 2 for x in c), c))
    return [c for _, c in sorted(out)][:kmax]


def superposition_state(M, compos):
    """Equal-weight sum of the product states of several compositions (same N and Z6 sector), normalised.
    Needed because K3 is the only term that mixes compositions: from a single product state two-site DMRG can lock
    into a block that is decoupled or weakly coupled (seen at L=32, z=0: the isolated 1111 block was lost)."""
    psi, _ = product_state(M, compos[0]); n = 1
    for c in compos[1:]:
        phi, _ = product_state(M, c)
        psi = psi.add(phi, 1.0, 1.0); n += 1
    psi.canonical_form()
    return psi


def product_state(M, compo):
    xs = place(word_of(tuple(compo), 'rr'), M.Lsites, M.m)
    masks = [0] * (M.Lsites // M.bs)
    for x in xs: masks[x // M.bs] |= 1 << (x % M.bs)
    return MPS.from_product_state(M.lat.mps_sites(), [f's{s}' for s in masks], bc='finite'), xs
