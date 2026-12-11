"""Vacancy + three hard-core fermion flavours on a d = 4 site (blockade/constrained gas, gl(3|1)-type).
Basis 0 = vacancy, 1,2,3 = flavour a.  Bond (one Hermitian 16x16 matrix): h = -t sum_a (|a0><0a| + h.c.) + J sum_{a,b} |ba><ab| + V sum_{a,b} |ab><ab|.
At t = J = 1, V = 0 this is h = -Pi_graded on the pair (vacancy bosonic, flavours fermionic: Pi|ab> = -|ba>),
the supersymmetric SU(3|1) t-J point (Sutherland/Schlottmann, integrable).  A nearest-neighbour hop of a hard-core
fermion between single-orbital sites needs no Jordan-Wigner string, so on open chains / iDMRG this IS the fermion
model; on rings the wrap bond would carry (-1)^(N-1).  The flavour part is the SU(3) AF swap.
Charges: flavour numbers (U(1)^3)."""
from common import *

def bond(t=1.0, J=1.0, V=0.0, susy=True):
    h = np.zeros((16, 16))
    idx = lambda a, b: 4 * a + b
    for a in (1, 2, 3):
        h[idx(a, 0), idx(0, a)] -= t; h[idx(0, a), idx(a, 0)] -= t
        for b in (1, 2, 3):
            if a != b:
                h[idx(b, a), idx(a, b)] += J      # graded swap: -Pi|ab> = +|ba> for two fermions
            else:
                h[idx(a, a), idx(a, a)] += J      # -Pi|aa> = +|aa>
            h[idx(a, b), idx(a, b)] += V
    return h.astype(complex)

QF = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
