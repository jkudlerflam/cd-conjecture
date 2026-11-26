"""Check that the valley exchange Sigma maps the qubit bond at phase phi exactly onto the bond at pi - phi.
Bond: H = sum_j [Jx X X + Jy Y Y + D (X Y - Y X) + 10 Z Z] + hz sum_j Z, w = e^{i phi}/80,
Jx = (1 + Re w)/2, Jy = (-1 + Re w)/2, D = Im w/2 (the C190 bond, as in contrib/qubit_detuned_quartet_20261118).
Sigma (REPORT 9.138) maps (Jx, Jy, D) -> (-Jy, -Jx, D), i.e. Re w -> -Re w, phi -> pi - phi.
Exact diagonalization of open chains: the full spectra at phi and pi - phi agree to machine precision, so every
Sigma-invariant quantity (the magnitude of the quartet coupling among them) is even in phi - pi/2."""
import numpy as np
from functools import reduce
X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Zm = np.diag([1.0, -1.0]).astype(complex); I = np.eye(2)
def op(L, ops):
    return reduce(np.kron, [ops.get(j, I) for j in range(L)])
def H(L, phi, hz=-19.976):
    w = np.exp(1j * phi) / 80; Jx, Jy, D = (1 + w.real) / 2, (-1 + w.real) / 2, w.imag / 2
    h = sum(Jx * op(L, {j: X, j + 1: X}) + Jy * op(L, {j: Y, j + 1: Y}) + D * (op(L, {j: X, j + 1: Y}) - op(L, {j: Y, j + 1: X}))
            + 10 * op(L, {j: Zm, j + 1: Zm}) for j in range(L - 1))
    return h + hz * sum(op(L, {j: Zm}) for j in range(L))
for L in (8, 10):
    for phi in (1.53, 1.50):
        e1 = np.linalg.eigvalsh(H(L, phi)); e2 = np.linalg.eigvalsh(H(L, np.pi - phi)); e3 = np.linalg.eigvalsh(H(L, np.pi / 2))
        print(f'L={L} phi={phi}: max |E(phi) - E(pi - phi)| = {np.abs(e1 - e2).max():.1e};  '
              f'max |E(phi) - E(pi/2)| = {np.abs(e1 - e3).max():.1e}  (spread of the spectrum {e1.max() - e1.min():.0f})')
