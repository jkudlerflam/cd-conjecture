"""Own spin-3/2 operators for the Sp(4) line (adversary; no teammate imports)."""
import numpy as np
s = 1.5
m = np.arange(s, -s - 1, -1)          # basis index 0..3 <-> Sz = 3/2..-3/2
Sz = np.diag(m)
Sp = np.zeros((4, 4))
for i in range(1, 4):
    Sp[i - 1, i] = np.sqrt(s * (s + 1) - m[i] * (m[i] + 1))
Sm = Sp.T
Sx = (Sp + Sm) / 2; Sy = (Sp - Sm) / 2j
I4 = np.eye(4)
SS = (np.kron(Sx, Sx) + np.kron(Sy, Sy) + np.kron(Sz, Sz)).real
Stot2 = 2 * SS + 2 * s * (s + 1) * np.eye(16)
proj = {}
for S in range(4):
    P = np.eye(16)
    for T in range(4):
        if T != S:
            P = P @ (Stot2 - T * (T + 1) * np.eye(16)) / (S * (S + 1) - T * (T + 1))
    proj[S] = P
SWAP = np.zeros((16, 16))
for a in range(4):
    for b in range(4):
        SWAP[4 * b + a, 4 * a + b] = 1
K = 4 * proj[0]
def bond_lam(lam):
    return SWAP + lam * K
if __name__ == "__main__":
    print("swap = P3+P1-P2-P0:", np.abs(SWAP - (proj[3] + proj[1] - proj[2] - proj[0])).max())
    print("PK=-K:", np.abs(SWAP @ K + K).max(), " K^2=4K:", np.abs(K @ K - 4 * K).max())
    # Yang-Baxter check of R(u) = u(u+k) 1 + (u+k) P - u K for k = +3, -3
    def R12(u, k):
        return u * (u + k) * np.eye(16) + (u + k) * SWAP - u * K
    def emb(R, pos):
        R4 = R.reshape(4, 4, 4, 4)
        out = np.zeros((4,) * 6)
        if pos == '12': out = np.einsum('abcd,ef->abecdf', R4, I4)
        if pos == '23': out = np.einsum('ab,cdef->acdbef', I4, R4)
        if pos == '13': out = np.einsum('acbd,ef->aebcfd', R4, I4)  # placeholder, fixed below
        return out.reshape(64, 64)
    P23 = np.kron(I4, SWAP)
    def R13(u, k):
        return P23 @ emb(R12(u, k), '12') @ P23
    for k in (3, -3, 1.5, -1.5):
        u, v = 0.37, 1.21
        lhs = emb(R12(u - v, k), '12') @ R13(u, k) @ emb(R12(v, k), '23')
        rhs = emb(R12(v, k), '23') @ R13(u, k) @ emb(R12(u - v, k), '12')
        print("kappa", k, "YBE residual", np.abs(lhs - rhs).max())
