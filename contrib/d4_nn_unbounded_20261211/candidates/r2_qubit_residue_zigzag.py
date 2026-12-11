"""r2_qubit_residue_zigzag: the residue ladder written as a qubit chain in zig-zag order (CONTROL candidates).

Workstream ladders_r2/qubit_emulation (see ../ladders_r2/qubit_emulation/README.md). Claude Opus 5.5, 2026-12-11.

Zig-zag order: chain qubit j, with A_x = 2x and B_x = 2x+1. Leg bonds A_x-A_{x+1}, B_x-B_{x+1} are (j, j+2) bonds
(range 3); rungs A_x-B_x are (2x, 2x+1) and diagonals B_x-A_{x+1} are (2x+1, 2x+2) (both nearest neighbour).

Literal qubit Hamiltonian (ring of n = 2L qubits):
    H = sum_j P(j, j+2) + r^6 sum_j [ -mu n_j ]
        + r^6 sum_{x} [ tau_R hop(2x, 2x+1) + W_R n_{2x} n_{2x+1} ]
        + r^6 sum_{x} [ tau_D hop(2x+1, 2x+2) + W_D n_{2x+1} n_{2x+2} ],
    P = |psi><psi|, psi = q r^2|00> - r|01> + r|10> + |11>, q = tan^2(pi/m),  hop = s+ s- + h.c.
variant='period2'  : tau_D = W_D = 0. This IS the round-1 residue ladder (quantum_residue_ladder.bond), a
                     range-3, period-2 qubit chain.
variant='onesite'  : tau_D = tau_R, W_D = W_R. One-site-invariant range-3 qubit chain:
                     H = sum_j [ P(j,j+2) + r^6 (tau hop(j,j+1) - mu n_j + W n_j n_{j+1}) ].

bond(): 16x16 NN bond of the blocked d=4 chain (site x = (A_x, B_x), state 2*nA+nB; two-site index 4*s+s').
qubit_terms(n): list of (coef, (qubits...), matrix) for the literal ring of n qubits (n even).

EXPECTED c: period2 = residue ladder (labels demix, bounded c, see constructions_quantum).
onesite: the residue labels are destroyed at the hop order (diagonal hop shifts the residue by one; proved at the
effective level), leaving a single-species constrained gas: bounded c (expected <= 1 at threshold).
"""
import numpy as np

SP = np.array([[0., 0.], [1., 0.]])   # |1><0|
NN = np.diag([0., 1.])


def parent(m=4, r=0.3):
    q = float(np.tan(np.pi / m) ** 2)
    psi = np.array([q * r * r, -r, r, 1.0])
    return np.outer(psi, psi)


def _couplings(variant, tau, W):
    if variant == 'period2':
        return tau, W, 0.0, 0.0
    if variant == 'onesite':
        return tau, W, tau, W
    raise ValueError(variant)


def qubit_terms(n, m=4, r=0.3, tau=1.3, mu=0.5, W=0.0, variant='onesite'):
    """Literal qubit terms on a ring of n qubits (zig-zag order). Matrices act on the listed qubits in order,
    basis index = sum_k bit_k * 2^(len-1-k)."""
    assert n % 2 == 0
    tR, WR, tD, WD = _couplings(variant, tau, W)
    P = parent(m, r)
    e6 = r ** 6
    hop = np.kron(SP, SP.T) + np.kron(SP.T, SP)
    nn2 = np.kron(NN, NN)
    T = []
    for j in range(n):
        T.append((1.0, (j, (j + 2) % n), P))
        T.append((-mu * e6, (j,), NN))
        tt, ww = (tR, WR) if j % 2 == 0 else (tD, WD)
        if tt:
            T.append((tt * e6, (j, (j + 1) % n), hop))
        if ww:
            T.append((ww * e6, (j, (j + 1) % n), nn2))
    return T


def _embed(M, pos, nq=4):
    """Embed operator M acting on qubits pos (tuple) into nq qubits (big-endian)."""
    k = len(pos)
    T = np.zeros((2 ** nq, 2 ** nq))
    for col in range(2 ** nq):
        bits = [(col >> (nq - 1 - i)) & 1 for i in range(nq)]
        c = sum(bits[p] << (k - 1 - i) for i, p in enumerate(pos))
        for rr in range(2 ** k):
            v = M[rr, c]
            if v != 0:
                nb = list(bits)
                for i, p in enumerate(pos):
                    nb[p] = (rr >> (k - 1 - i)) & 1
                T[sum(b << (nq - 1 - i) for i, b in enumerate(nb)), col] += v
    return T


def bond(m=4, r=0.3, tau=1.3, mu=0.5, W=0.0, variant='onesite'):
    """Blocked d=4 bond on rungs x, x+1 = qubits (A_x, B_x, A_{x+1}, B_{x+1}) = positions 0,1,2,3."""
    tR, WR, tD, WD = _couplings(variant, tau, W)
    P = parent(m, r)
    e6 = r ** 6
    hop = np.kron(SP, SP.T) + np.kron(SP.T, SP)
    nn2 = np.kron(NN, NN)
    h = _embed(P, (0, 2)) + _embed(P, (1, 3))
    o = e6 * (tR * hop + WR * nn2 - mu * (np.kron(NN, np.eye(2)) + np.kron(np.eye(2), NN)))
    h += 0.5 * (_embed(o, (0, 1)) + _embed(o, (2, 3)))
    h += e6 * _embed(tD * hop + WD * nn2, (1, 2))      # diagonal B_x - A_{x+1}
    return h


if __name__ == '__main__':
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from quantum_residue_ladder import bond as b0
    for kw in (dict(), dict(m=3, r=0.2, tau=0.7, mu=-0.3, W=1.1)):
        print('period2 == round-1 residue ladder bond:', np.abs(bond(variant='period2', **kw) - b0(**kw)).max())
    h = bond()
    print('onesite hermitian', np.allclose(h, h.T), 'norm', np.linalg.norm(h))
