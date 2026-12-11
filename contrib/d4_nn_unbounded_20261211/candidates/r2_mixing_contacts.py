"""r2_mixing_contacts: residue ladder + every residue-content-preserving inter-leg term (round 2, mixing workstream).

Claude Opus 5.5, 2026-12-11. See ../ladders_r2/mixing/README.md. NOT a positive candidate: a test bed whose
leading model is ladders_r2/mixing/effmodel_contacts.py. It shows what NN inter-leg terms can and cannot do for
miscibility (requirement 2').

Local basis (d=4): s = 2*nA + nB (0=|0_A0_B>, 1=|0_A1_B>, 2=|1_A0_B>, 3=|1_A1_B>); two-site index 4*s + s'.

Bond (rungs x, y=x+1):
  h = P_A(x,y) + P_B(x,y) + (1/2)[o(x) + o(y)] + r^k [ Vp nA(x)nB(y) + Vm nB(x)nA(y) + X (|B_x A_y><A_x B_y| + h.c.) ]
  P = |psi><psi| per leg, psi = q r^2|00> - r|01> + r|10> + |11>, q = tan^2(pi/m)  (exact period-m parent)
  o = r^k [ tau (s+_A s-_B + h.c.) - mu (nA + nB) + W nA nB ]
  k = 6 for m = 3, 4 (leg dynamics first at r^6); k = 8 for m = 5, 6 (first leg hop at r^8, t5, t6 of
  qubit_resonance_hierarchy_20261116). Leg-hop amplitude t_m: t_4 = 1, t_3 = 128/3 (in units r^6).
Hierarchy: blockade O(1), r^2, r^4 constraints; all dynamics and all inter-leg terms at r^k.

Expected effective model (exact at order r^k, checked numerically for m=3,4 by
ladders_r2/mixing/literal_check.py): H_A + H_B + tau R + W sum nA nB + Vp sum nA(x)nB(x+1) + Vm sum nB(x)nA(x+1)
+ X (plaquette pair exchange) - mu N, conserving the residue content (n_0..n_{m-1}).
[proved] On the leg blockade manifold these five inter-leg terms (plus one-body terms) are ALL the content-
preserving NN inter-leg operators; every 3-occupation two-rung configuration contains a blocked same-leg pair.
Findings (README): [numerical] for m=3 a window (tau=t, W=10t, X=-2t, Vp=Vm in [-2.1,-2.31]t) has mixed
residue sectors lowest with no bound clusters at N=3,4 (2' met at few-body level, exchange at the hop order); diagonal contacts only touch residue differences +-1, rung contact only 0; so for m>=4 the
residue-difference-2 pairs stay above like pairs [numerical], and for m=3 the unlike attraction needed for (2')
binds (2,2) four-particle clusters first [numerical].
Zig-zag (range-3 qubit, one-site invariant) compatibility: NO with tau != 0 (rung hop = residue-changing diagonal hop).
"""
import numpy as np


def _leg_embed(M, pos):
    T = np.zeros((16, 16))
    for col in range(16):
        bits = [(col >> (3 - k)) & 1 for k in range(4)]
        c2 = 2 * bits[pos[0]] + bits[pos[1]]
        for r2 in range(4):
            v = M[r2, c2]
            if v != 0:
                nb = list(bits); nb[pos[0]] = r2 >> 1; nb[pos[1]] = r2 & 1
                T[sum(b << (3 - k) for k, b in enumerate(nb)), col] += v
    return T


def order(m):
    return 6 if m in (3, 4) else 8


T3 = 128 / 3   # leg hop amplitude of the m=3 leading model, units r^6
# m=3 "mixing point" (units r^6): tau = t, W = 10 t, Vp = Vm = -2.2 t, X = -2 t, t = 128/3.  Mixed residue sectors
# lowest and unbound in N=3 (L=48,72) and N=4 (L=36,48) [numerical]; window Vp=Vm in about [-2.1, -2.31] t at X=-2t.
MIX3 = dict(tau=T3, W=10 * T3, Vp=-2.2 * T3, Vm=-2.2 * T3, X=-2 * T3, mu=0.0)


def bond(m=3, r=0.03, tau=MIX3['tau'], mu=0.0, W=MIX3['W'], Vp=MIX3['Vp'], Vm=MIX3['Vm'], X=MIX3['X'], k=None):
    """Couplings tau, mu, W, Vp, Vm, X are coefficients of r^k (k = order(m) by default). Defaults: m=3 mixing
    point. The leading model is reliable only for r <~ 0.03 (literal error ~2 r^6-units at r=0.03, i.e. ~0.05 t,
    comparable to the sector splittings ~0.05-0.1 t): blockade 1 vs dynamics ~42 r^6 ~ 3e-8 at r=0.03."""
    k = order(m) if k is None else k
    q = float(np.tan(np.pi / m) ** 2)
    psi = np.array([q * r * r, -r, r, 1.0])
    P = np.outer(psi, psi)
    h = _leg_embed(P, (0, 2)) + _leg_embed(P, (1, 3))
    o = np.zeros((4, 4))
    o[1, 2] = o[2, 1] = tau
    o += np.diag([0.0, -mu, -mu, -2 * mu + W])
    h += 0.5 * r ** k * (np.kron(o, np.eye(4)) + np.kron(np.eye(4), o))
    d = np.zeros(16)
    for s in range(4):
        for s2 in range(4):
            nAx, nBx, nAy, nBy = s >> 1, s & 1, s2 >> 1, s2 & 1
            d[4 * s + s2] = Vp * nAx * nBy + Vm * nBx * nAy
    h += r ** k * np.diag(d)
    h[4 * 1 + 2, 4 * 2 + 1] += r ** k * X      # |B_x A_y> <- |A_x B_y|
    h[4 * 2 + 1, 4 * 1 + 2] += r ** k * X
    return h


if __name__ == '__main__':
    h = bond(3, 0.2, 1, 0.3, 2, -1, -1.5, 0.7)
    print('hermitian', np.allclose(h, h.T), 'norm', np.linalg.norm(h))
