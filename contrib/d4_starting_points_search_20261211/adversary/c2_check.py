"""C2: two decoupled copies of a qubit bond b (A and B legs) vs range-3 qubit ring sum_i b_{i,i+2} (2L qubits).
Independent construction; compares full spectra at L=4 (d=4 ring) and 8-qubit ring."""
import numpy as np
X = np.array([[0, 1], [1, 0]]); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1]); I = np.eye(2)
d_, h_ = 3 / 16, 1.783
b = (1 + d_) / 2 * np.kron(X, Y) + (1 - d_) / 2 * np.kron(Y, X) + np.kron(Z, Z) - h_ / 2 * (np.kron(Z, I) + np.kron(I, Z))
def two_site_on(n, i, j, op):  # op on qubits (i,j) of n qubits
    op = op.reshape(2, 2, 2, 2)
    def apply(v):
        T = v.reshape([2] * n)
        T = np.tensordot(op, T, axes=([2, 3], [i, j]))
        T = np.moveaxis(T, [0, 1], [i, j])
        return T.reshape(-1)
    M = np.zeros((2 ** n, 2 ** n), complex)
    for k in range(2 ** n):
        e = np.zeros(2 ** n, complex); e[k] = 1; M[:, k] = apply(e)
    return M
n = 8
H3 = sum(two_site_on(n, i, (i + 2) % n, b) for i in range(n))
# d=4 ring: site j = qubits (A_j, B_j); bond = b on A_j A_{j+1} + b on B_j B_{j+1}
# with qubit ordering A0 B0 A1 B1 ... this IS the same Hilbert space: A_j = qubit 2j, B_j = qubit 2j+1
H4 = sum(two_site_on(n, 2 * j, (2 * j + 2) % n, b) + two_site_on(n, 2 * j + 1, (2 * j + 3) % n, b) for j in range(4))
e3 = np.linalg.eigvalsh(H3); e4 = np.linalg.eigvalsh(H4)
print('range-3 ring vs d=4 two-copy ring, max spectral diff:', np.abs(e3 - e4).max(), ' operator diff:', np.abs(H3 - H4).max())
# ground energy = 2 x qubit ring E0 at L=4
Hq = sum(two_site_on(4, i, (i + 1) % 4, b) for i in range(4))
print('E0(d=4,L=4) - 2 E0(qubit,L=4):', e4[0] - 2 * np.linalg.eigvalsh(Hq)[0])
