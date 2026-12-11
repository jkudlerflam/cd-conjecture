"""quantum_residue_ladder: two-leg ladder of resonant rank-one qubit parents with a rung hop (CONTROL candidate).

Workstream constructions_quantum (see ../constructions_quantum/README.md). Claude Opus 5.5, 2026-12-11.

Local basis (d=4): site state s = 2*nA + nB, i.e. 0=|0_A 0_B>, 1=|0_A 1_B>, 2=|1_A 0_B>, 3=|1_A 1_B>.
Two-site index = 4*s + s' for the ordered pair (s at x, s' at x+1).

Bond (one per pair of adjacent rungs):
  h = P_A(x,x+1) + P_B(x,x+1) + (1/2)[o(x) + o(x+1)],
  P = |psi><psi| on the two qubits of one leg, psi = q r^2|00> - r|01> + r|10> + |11>  (unnormalized),
  o = r^6 [ tau (s+_A s-_B + h.c.) - mu (nA + nB) + W nA nB ]   (on-site rung term).
Each leg alone is the exact period-m rank-one parent of contrib/qubit_resonance_hierarchy_20261116 with
q = q_m = tan^2(pi/m) (m=4 <-> q=1, m=3 <-> q=3).

What it does [proved/numerical, ../constructions_quantum/README.md]:
  * at order r^6 (q=1, m=4) the low-energy model is H_A + H_B + tau R - mu N with H_leg the known q=1 leading model
    (hop by m=4, residue-conserving); checked against the literal legs to O(r^7) (error 0.53, 0.27, 0.135 at
    r = 0.12, 0.06, 0.03 on L=8 rungs, 169 levels);
  * colour (residue) order is NOT conserved: particles pass via the other leg at the same order r^6 (requirement 2 met);
  * but the leading model DEMIXES: every tested sector with mixed residues lies far above the single-residue one
    (e.g. L=32, N=4, tau=3: -11.06 single residue vs -6.79 for one particle of each residue), so the residue labels
    order ferromagnetically and do not give extra modes.

EXPECTED c: bounded, small (0 or 1 at the leading-model threshold; not growing with m). Use as a control.
The r^6 hierarchy (blockade scale 1 vs dynamics r^6) makes this unsuitable for direct DMRG at r < 0.3.
Defaults: m=4 (q=1), r=0.3, tau=1.3, mu=0.5, W=0.
"""
import numpy as np


def bond(m=4, r=0.3, tau=1.3, mu=0.5, W=0.0):
    q = float(np.tan(np.pi / m) ** 2)
    psi = np.array([q * r * r, -r, r, 1.0])
    P = np.outer(psi, psi)                      # leg bond on |n_x n_{x+1}>
    I2 = np.eye(2)
    # site = (A,B) with index 2*nA+nB ; two-site space ordered (A_x, B_x, A_y, B_y)
    # leg A acts on qubits (A_x, A_y) = positions 0,2 ; leg B on (B_x, B_y) = positions 1,3
    def on_legs(M, pos):
        T = np.zeros((16, 16))
        for col in range(16):
            bits = [(col >> (3 - k)) & 1 for k in range(4)]
            c2 = 2 * bits[pos[0]] + bits[pos[1]]
            for r2 in range(4):
                v = M[r2, c2]
                if v != 0:
                    nb = list(bits); nb[pos[0]] = r2 >> 1; nb[pos[1]] = r2 & 1
                    row = sum(b << (3 - k) for k, b in enumerate(nb))
                    T[row, col] += v
        return T
    h = on_legs(P, (0, 2)) + on_legs(P, (1, 3))
    o = np.zeros((4, 4))
    o[1, 2] = o[2, 1] = tau            # |0_A1_B> <-> |1_A0_B>
    o += np.diag([0.0, -mu, -mu, -2 * mu + W])
    o *= r ** 6
    h += 0.5 * (np.kron(o, np.eye(4)) + np.kron(np.eye(4), o))
    return h


if __name__ == '__main__':
    h = bond()
    print('hermitian', np.allclose(h, h.T.conj()), 'norm', np.linalg.norm(h))
