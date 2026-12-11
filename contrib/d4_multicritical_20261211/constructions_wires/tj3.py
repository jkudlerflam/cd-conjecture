"""Vacancy + three hard-core fermion flavours on a d = 4 site (blockade/constrained gas, gl(3|1)-type).
Basis 0 = vacancy, 1,2,3 = flavour a.  Bond (one Hermitian 16x16 matrix, no Jordan-Wigner string is needed for
NN hops of single-orbital sites; on rings the wrap bond carries (-1)^(N-1), ignored => use open chains):
  h = -t sum_a (|a0><0a| + h.c.) + J sum_{a!=b} (|ab><ba| - |ab><ab|)/2*(-1)*(-1) ...
We use the graded-permutation form  h = -t*Hop + J*(Ex - Diag) + V * n n  with
  Hop = sum_a |a0><0a| + |0a><a0|,  Ex = sum_{a!=b} |ab><ba| (fermionic exchange sign absorbed: SU(3) AF exchange),
  Diag = sum_{a!=b} |ab><ab|,  NN = sum_{a,b} |ab><ab|.
At t = J = 1, V = 0, -t Hop + J (Ex + sum_a |aa><aa|) - ... equals -Pi_graded + const on occupied pairs
(supersymmetric SU(3|1) t-J point, integrable).  Charges: flavour numbers (U(1)^3)."""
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
