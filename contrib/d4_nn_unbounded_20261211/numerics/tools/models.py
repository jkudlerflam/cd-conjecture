"""Calibration bonds for d=4 nearest-neighbour chains (16x16, basis |a>|b>, index a*4+b).

Site = two qubits (A, B) where relevant: local index a = 2*a_A + a_B.
Each function returns (h, info) with info = dict(c=exact c or None, charges=..., note=...).
On-site terms are split symmetrically over the two bonds touching a site: h += (o x 1 + 1 x o)/2.
"""
import numpy as np

I2 = np.eye(2); X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1.]).astype(complex)
I4 = np.eye(4)


def kron(*a):
    out = np.array([[1.0 + 0j]])
    for x in a:
        out = np.kron(out, x)
    return out


def ladder_bond(hA=None, hB=None, onsite=None):
    """d=4 bond from a two-leg ladder: hA acts on (A_j, A_{j+1}) [4x4], hB on (B_j,B_{j+1}), onsite on (A_j,B_j) [4x4].
    Returns 16x16 in basis (A_j B_j)(A_{j+1} B_{j+1})."""
    h = np.zeros((16, 16), complex)
    # reorder: kron(A_j,A_{j+1},B_j,B_{j+1}) -> (A_j,B_j,A_{j+1},B_{j+1})
    def perm(op4):  # op on (A_j A_{j+1} B_j B_{j+1}) 16x16 -> site order
        T = op4.reshape([2] * 8)
        # axes out: Aj, Aj1, Bj, Bj1 ; in same. want Aj,Bj,Aj1,Bj1
        T = T.transpose(0, 2, 1, 3, 4, 6, 5, 7)
        return T.reshape(16, 16)
    if hA is not None:
        h += perm(np.kron(hA, np.eye(4)))
    if hB is not None:
        h += perm(np.kron(np.eye(4), hB))
    if onsite is not None:
        h += 0.5 * (np.kron(onsite, I4) + np.kron(I4, onsite))
    return h


def onsite_sym(o):
    d = o.shape[0]
    return 0.5 * (np.kron(o, np.eye(d)) + np.kron(np.eye(d), o))


def xx(J=1.0):
    return J * (kron(X, X) + kron(Y, Y)) / 2   # = J (S+S- + h.c.) ; free-fermion band -2J cos k? (see tests)


def tfim():
    return -kron(Z, Z) - 0.5 * (kron(X, I2) + kron(I2, X))


def su4_uls():
    """H = sum P_{j,j+1} (swap), antiferromagnetic SU(4): SU(4)_1, c=3, v = pi/2 (Sutherland)."""
    P = np.zeros((16, 16))
    for a in range(4):
        for b in range(4):
            P[b * 4 + a, a * 4 + b] = 1
    return P.astype(complex), dict(c=3.0, charges=None, note='SU(4) ULS swap chain')


def two_xx(JB=1.0):
    h = ladder_bond(xx(1.0), xx(JB))
    # charges: number of up spins on A and B; use total (U(1) diag)
    return h, dict(c=2.0, charges=[0, 1, 1, 2], note=f'two decoupled XX legs, J_B={JB}')


def xx_spectator(g=1.0):
    h = ladder_bond(xx(1.0), None, onsite=g * np.kron(I2, Z))
    return h, dict(c=1.0, charges=[0, 0, 1, 1], note='XX leg + spectator qubit in field')


def ising2():
    h = ladder_bond(tfim(), tfim())
    return h, dict(c=1.0, charges=None, note='two decoupled critical TFIM legs')


def heis_ladder(Jr=1.0):
    S = [X / 2, Y / 2, Z / 2]
    heis = sum(kron(s, s) for s in S)
    h = ladder_bond(heis, heis, onsite=Jr * heis)
    return h, dict(c=0.0, charges=[0, 1, 1, 2], note=f'Heisenberg two-leg ladder J_rung={Jr} (gapped)')


def spin1_ops():
    Sz = np.diag([1., 0, -1]); Sp = np.sqrt(2) * np.diag([1., 1], 1)
    Sx = (Sp + Sp.T) / 2; Sy = (Sp - Sp.T) / (2j)
    return Sx, Sy, Sz


def aklt_plus_singlet(D=2.0):
    """Spin-1 AKLT on states 0..2, a fourth state 3 inert with on-site energy D.  Gapped, unique GS."""
    Sx, Sy, Sz = spin1_ops()
    SS = sum(np.kron(s, s) for s in (Sx, Sy, Sz))
    h3 = SS + SS @ SS / 3
    E = np.zeros((4, 3)); E[:3, :3] = np.eye(3)
    P = np.kron(E, E)
    h = P @ h3 @ P.T + onsite_sym(np.diag([0, 0, 0, D]).astype(complex))
    return h.astype(complex), dict(c=0.0, charges=[1, 0, -1, 0], note='spin-1 AKLT + inert 4th state (gapped)')


CALIB = {
    'su4': su4_uls,
    'two_xx': two_xx,
    'two_xx_v03': lambda: two_xx(0.3),
    'xx_spec': xx_spectator,
    'ising2': ising2,
    'ladder': heis_ladder,
    'aklt': aklt_plus_singlet,
}
