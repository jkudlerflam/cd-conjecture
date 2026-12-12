"""Referee check of PROOF.md section 12, 'The forward terms': the second-order
readout coefficient C_ij = <D_i v, (H_v - e_v)^+ D_j v> is positive for i != j.
H_v = -q Adj - |0><0| on clock positions 0..n, D_i = diag(1_{j>i}).
Also checks the closed form sum_j I_i(j) I_k(j) / (q v_j v_{j+1}).
Run: python3 -B referee/readout_sign.py"""
import numpy as np

worst_min, worst_err = np.inf, 0.0
for n in range(1, 9):
    for q in (0.25, 0.1, 1 / 16, 0.01):
        m = n + 1
        H = -q * (np.eye(m, k=1) + np.eye(m, k=-1))
        H[0, 0] = -1
        w, U = np.linalg.eigh(H)
        v = U[:, 0] * np.sign(U[0, 0])
        Rp = sum(np.outer(U[:, k], U[:, k]) / (w[k] - w[0]) for k in range(1, m))
        D = [np.diag([1.0 if j > i else 0.0 for j in range(m)]) for i in range(n)]
        C = np.array([[D[i] @ v @ Rp @ D[k] @ v for k in range(n)] for i in range(n)])
        pi = v ** 2
        Pc = np.cumsum(pi)
        tail = np.array([pi[j + 1:].sum() for j in range(m)])  # 1 - Pc, no cancellation
        I = np.array([[-Pc[min(i, j)] * tail[max(i, j)] for j in range(m - 1)]
                      for i in range(n)])
        Cf = np.array([[sum(I[i, j] * I[k, j] / (q * v[j] * v[j + 1]) for j in range(m - 1))
                        for k in range(n)] for i in range(n)])
        worst_err = max(worst_err, np.max(np.abs(C - Cf)) / np.max(np.abs(C)))
        off = C[~np.eye(n, dtype=bool)]
        if off.size:
            worst_min = min(worst_min, (off / np.max(np.abs(C))).min())
print("min relative off-diagonal C_ij over n=2..8, four q values:", worst_min)
print("max relative error of the closed current formula:", worst_err)
