"""Temperley-Lieb rank-one points at d=4: kernel dimensions of H0 = sum_i e_i, e = |psi><psi|.
psi_O = sum_a |aa> (O(4) / pair-flip), psi_Sp = symplectic singlet. Open chains."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
def chain(L, h, periodic=False):
    d = 4; H = sparse.csr_matrix((d**L, d**L))
    for x in range(L - (0 if periodic else 1)):
        y = (x + 1) % L
        left = sparse.identity(d**x); right = sparse.identity(d**(L - x - 2)) if y == x + 1 else None
        if y == x + 1:
            H = H + sparse.kron(sparse.kron(left, sparse.csr_matrix(h)), right)
    return H.tocsr()
psiO = np.zeros(16); [psiO.__setitem__(5 * a, 1) for a in range(4)]
J = np.array([[0, 0, 0, 1], [0, 0, -1, 0], [0, 1, 0, 0], [-1, 0, 0, 0.]]); psiS = J.reshape(16)
for name, psi in (('O(4) pair-flip', psiO), ('Sp(4) singlet', psiS)):
    e = np.outer(psi, psi)
    e2 = e @ e
    dims = []
    for L in range(2, 8):
        H = chain(L, e)
        if H.shape[0] <= 4096:
            w = np.linalg.eigvalsh(H.toarray())
        else:
            w = eigsh(H, k=min(H.shape[0] - 2, 3000), which='SA')[0] if L == 6 else None
        dims.append(int(np.sum(np.abs(w) < 1e-9)) if w is not None else None)
    print(name, 'e^2=beta e, beta =', e2[0, 0] / e[0, 0] if e[0, 0] else np.trace(e2) / np.trace(e), 'kernel dims L=2..', dims)
print('Chebyshev a_L = 4a_{L-1} - a_{L-2}:', [15, 56, 209, 780, 2911])
