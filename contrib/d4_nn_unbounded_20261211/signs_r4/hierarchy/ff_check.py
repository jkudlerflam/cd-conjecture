"""Check obc_c on exact free-fermion open chains (c = 1 per chain)."""
from common import *
def ffS(L, N):
    H = -np.eye(L, k=1) - np.eye(L, k=-1)
    w, U = np.linalg.eigh(H); C = U[:, :N] @ U[:, :N].T
    S = []
    for l in range(1, L):
        e = np.linalg.eigvalsh(C[:l, :l]); e = e[(e > 1e-12) & (e < 1 - 1e-12)]
        S.append(float(-(e * np.log(e) + (1 - e) * np.log(1 - e)).sum()))
    return np.array(S)
for L in [48, 64, 96]:
    for N in [L // 2, (3 * L) // 4]:
        print(L, N, obc_c(ffS(L, N), L))
