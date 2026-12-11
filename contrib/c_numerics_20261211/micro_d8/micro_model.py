"""Literal eight-state bond (contrib/d8_wall_band_20261204/bond.py) as a tenpy model,
restricted to the exact wall sector: wall sites carry {P,Q} (dim 2), bulk sites the six
bulk letters (dim 6).  The additive charge Q of bond.py is conserved.

Open chain:  P [n+2 bulk] P [n+2 bulk] ... P   (N cells, N+1 walls, N(n+3)+1 sites).
On-site energies are applied once per site (bond.py splits them half/half over the two
incident bonds; on a ring that is identical, on the open chain it differs only at the two
end sites, which we treat with the full on-site energy).
"""
import os
import sys
from itertools import product

import numpy as np
from tenpy.linalg import np_conserved as npc
from tenpy.networks.site import Site
from tenpy.models.lattice import TrivialLattice
from tenpy.models.model import CouplingModel, MPOModel

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "d8_wall_band_20261204"))
import bond as B  # noqa: E402

BULK = list(B.BULK)
WALL = list(B.WALL)


def make_site(letters, conserve=True):
    q = [[B.CHARGE[x]] for x in letters]
    if conserve:
        chinfo = npc.ChargeInfo([1], ["Q"])
        leg = npc.LegCharge.from_qflat(chinfo, q)
    else:
        leg = npc.LegCharge.from_trivial(len(letters))
    ops = {}
    d = len(letters)
    for i, x in enumerate(letters):
        for j, y in enumerate(letters):
            M = np.zeros((d, d))
            M[i, j] = 1.0
            ops["K_%s_%s" % (x, y)] = M   # |x><y|
    site = Site(leg, letters, sort_charge=True, **ops)
    return site


def check_restriction_exact(w=0.125):
    """The bond never creates/destroys a wall letter at a bulk site or vice versa."""
    for src, dst, amp, fam in B.rules(w):
        for s, d in zip(src, dst):
            assert (s in WALL) == (d in WALL), (src, dst)
    # also check on the numeric 64x64 bond
    bnd = B.full_bond(w, 3.0, 0.3, 0.1, 7.0, field=0.01, termination=1.0)
    pairs = list(product(B.LETTERS, repeat=2))
    typ = [tuple(x in WALL for x in p) for p in pairs]
    for i, j in zip(*np.nonzero(bnd)):
        assert typ[i] == typ[j]
    return True


def onsite_energies(p):
    lam, U = p["lam"], p["U"]
    wall_energy = 2*lam + p.get("wall_mu", 0.0)*lam**2
    a, D = p.get("a", 4.0), p["D"]
    return {"0": 0.0, "1": p.get("field", 0.0), "A": a, "B": a,
            "XA": a + D, "XB": a + D, "P": wall_energy, "Q": U + wall_energy}


def layout(n, N):
    """Letter-type list for the open chain with walls at both ends."""
    kinds = []
    for c in range(N):
        kinds.append("W")
        kinds += ["B"]*(n+2)
    kinds.append("W")
    return kinds


class MicroD8(CouplingModel, MPOModel):
    def __init__(self, p, conserve=True):
        n, N = p["n"], p["N"]
        wsite, bsite = make_site(WALL, conserve), make_site(BULK, conserve)
        kinds = layout(n, N)
        sites = [wsite if k == "W" else bsite for k in kinds]
        lat = TrivialLattice(sites, bc_MPS="finite", bc="open")
        CouplingModel.__init__(self, lat)
        E = onsite_energies(p)
        for i, k in enumerate(kinds):
            letters = WALL if k == "W" else BULK
            for x in letters:
                if E[x] != 0:
                    self.add_onsite_term(E[x], i, "K_%s_%s" % (x, x))
        weights = {"base": 1.0, "conversion": p["g"], "wall": np.sqrt(p["lam"]*p["U"])}
        rules = B.rules(p["w"])
        # optional weak imaginary data exchange (chirality/): not used for n=2,3
        for i in range(len(kinds)-1):
            li = WALL if kinds[i] == "W" else BULK
            lj = WALL if kinds[i+1] == "W" else BULK
            for src, dst, amp, fam in rules:
                if src[0] in li and src[1] in lj:
                    c = weights[fam]*amp
                    self.add_coupling_term(c, i, i+1, "K_%s_%s" % (dst[0], src[0]),
                                           "K_%s_%s" % (dst[1], src[1]), plus_hc=True)
            term = p.get("termination", 0.0)
            if term and kinds[i] == "W":
                for h in ("XA", "XB"):
                    self.add_coupling_term(term, i, i+1, "K_P_P", "K_%s_%s" % (h, h))
        MPOModel.__init__(self, lat, self.calc_H_MPO())
        self.kinds = kinds
        self.p = p


# ---------------- matrix-free reference built directly from bond.py -----------------

def reference_apply(p, psi_tensor, kinds):
    """Apply sum of bond.py 64x64 bonds (restricted) + end half-energies to a dense tensor."""
    bnd = B.full_bond(p["w"], p["D"], p["g"], p["lam"], p["U"], field=p.get("field", 0.0),
                      a=p.get("a", 4.0), termination=p.get("termination", 0.0),
                      wall_mu=p.get("wall_mu", 0.0))
    L = B.LETTERS
    idx = {"W": [L.index(x) for x in WALL], "B": [L.index(x) for x in BULK]}
    bnd4 = bnd.reshape(8, 8, 8, 8)
    out = np.zeros_like(psi_tensor)
    nsite = len(kinds)
    for i in range(nsite-1):
        ia, ib = idx[kinds[i]], idx[kinds[i+1]]
        h = bnd4[np.ix_(ia, ib, ia, ib)]
        t = np.tensordot(h, psi_tensor, axes=([2, 3], [i, i+1]))
        out += np.moveaxis(t, [0, 1], [i, i+1])
    E = onsite_energies(p)
    for i in (0, nsite-1):
        letters = WALL if kinds[i] == "W" else BULK
        e = np.array([E[x] for x in letters])*0.5
        shape = [1]*nsite
        shape[i] = len(letters)
        out += e.reshape(shape)*psi_tensor
    return out
