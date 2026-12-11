"""Adversary: static orbital-0 susceptibility chi00(q) of the free chiral rail (own symbol from audit_intervals T).
chi_jj(q) = (1/N) sum_k sum_{a,b} [f_a(k)-f_b(k+q)]/(E_b(k+q)-E_a(k)) |U_ja(k)|^2 |U_jb(k+q)|^2  (T=0, both orderings).
usage: python3 adv_chi00.py n e beta N"""
import sys, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "d8_arbitrary_chirality_20261207"))
from flint import ctx
from audit_intervals import physical_transfer
n, e, bs, N = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
ctx.prec = 1024 + 160 * n
t = physical_transfer(n, 4 ** (n + 4)); s = abs(t[0, 0])
T = np.array([[float((t[i, j] / s).mid()) for j in range(n)] for i in range(n)])
beta = np.pi / 3 if bs == "pi/3" else float(bs)
u = 10.0 ** (-e); chi = beta * u
J = np.diag(np.ones(n - 1), 1) - np.diag(np.ones(n - 1), -1)
ks = 2 * np.pi * (np.arange(N) + 0.5) / N
H = np.exp(1j * ks)[:, None, None] * T + np.exp(-1j * ks)[:, None, None] * T.T + u * np.eye(n) + 1j * chi * J
E, U = np.linalg.eigh(H)
print("diag T", np.diag(T))
for q in [np.pi, np.pi / 2]:
    sft = int(round(q / (2 * np.pi) * N))
    E2 = np.roll(E, -sft, axis=0); U2 = np.roll(U, -sft, axis=0)
    out = []
    for j in range(min(n, 2)):
        w1 = np.abs(U[:, j, :]) ** 2; w2 = np.abs(U2[:, j, :]) ** 2
        occ1 = E < 0; occ2 = E2 < 0
        num = occ1[:, :, None].astype(float) - occ2[:, None, :]
        den = E2[:, None, :] - E[:, :, None]
        m = num != 0
        val = np.where(m, num / np.where(m, den, 1), 0) * w1[:, :, None] * w2[:, None, :]
        out.append(val.sum() / N)
    print(f"n={n} e={e} q={q:.4f}: chi_jj for j=0,1:", out)
